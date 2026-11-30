// sw_antidiag_opt.c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <omp.h>
#include <immintrin.h>

#ifndef MATCH
#define MATCH     2
#define MISMATCH -1
#define GAP      -2
#endif

// Allocate zeroed, 64-byte aligned int32 array of length 'len'
static inline int32_t *aligned_int32_alloc(size_t len) {
    void *p = NULL;
    if (posix_memalign(&p, 64, len * sizeof(int32_t)) != 0) return NULL;
    // do NOT memset here for large allocations; caller will clear as needed
    return (int32_t*)p;
}

// generate random DNA-like sequence (A/C/G/T)
void generate_sequence(char *seq, int n) {
    const char alphabet[] = "ACGT";
    for (int i = 0; i < n; ++i) seq[i] = alphabet[rand() % 4];
    seq[n] = '\0';
}

// Simple anti-diagonal Smith-Waterman: returns maximum score
int smith_waterman_antidiag_simple(const char *s1, const char *s2, int len1, int len2) {
    if (len1 <= 0 || len2 <= 0) return 0;

    // max cells on any diagonal
    int max_diag = (len1 < len2) ? len1 : len2;
    if (max_diag <= 0) return 0;

    // single contiguous block for three diagonals -> better locality
    int32_t *block = aligned_int32_alloc((size_t)max_diag * 3);
    if (!block) {
        fprintf(stderr, "Allocation failed\n");
        return 0;
    }
    int32_t *prev2 = block;
    int32_t *prev1 = block + max_diag;
    int32_t *curr  = block + 2 * max_diag;

    // initially zero all (cheap once)
    memset(block, 0, (size_t)max_diag * 3 * sizeof(int32_t));

    int32_t global_max = 0;
    int max_threads = omp_get_num_procs();
    int32_t *thread_max = calloc((size_t)max_threads, sizeof(int32_t));
    if (!thread_max) {
        fprintf(stderr, "Allocation failed\n");
        free(block);
        return 0;
    }

    int i_start = 0, i_end = 0, diag_len = 0;
    int i_start_k1 = 0, i_end_k1 = 0, diag_len_k1 = 0;
    int i_start_k2 = 0, i_end_k2 = 0, diag_len_k2 = 0;
    int i_start_local = 0, i_start_k1_local = 0, i_start_k2_local = 0;
    int dk1 = 0, dk2 = 0;

    if (len1 > 8000)
        omp_set_num_threads(omp_get_num_procs() / 2);
    else
        omp_set_num_threads(1);

    // One persistent OpenMP region is reused for all anti-diagonals. This
    // avoids creating and destroying a thread team for every diagonal.
    #pragma omp parallel shared(prev2, prev1, curr, global_max, i_start, i_end, diag_len, i_start_k1, i_end_k1, diag_len_k1, i_start_k2, i_end_k2, diag_len_k2, i_start_local, i_start_k1_local, i_start_k2_local, dk1, dk2)
    {
        int thread_id = omp_get_thread_num();
        for (int k = 2; k <= len1 + len2; ++k) {
            #pragma omp single
            {
                i_start = (k - len2 > 1) ? (k - len2) : 1;
                i_end   = (k - 1 < len1) ? (k - 1) : len1;
                diag_len = (i_end >= i_start) ? (i_end - i_start + 1) : 0;

                // Precompute previous diagonals' ranges.
                i_start_k1 = ((k-1) - len2 > 1) ? ((k-1) - len2) : 1;
                i_end_k1   = ((k-1) - 1 < len1) ? ((k-1) - 1) : len1;
                diag_len_k1 = (i_end_k1 >= i_start_k1) ? (i_end_k1 - i_start_k1 + 1) : 0;

                i_start_k2 = ((k-2) - len2 > 1) ? ((k-2) - len2) : 1;
                i_end_k2   = ((k-2) - 1 < len1) ? ((k-2) - 1) : len1;
                diag_len_k2 = (i_end_k2 >= i_start_k2) ? (i_end_k2 - i_start_k2 + 1) : 0;

                i_start_local = i_start;
                i_start_k1_local = i_start_k1;
                i_start_k2_local = i_start_k2;
                dk1 = diag_len_k1;
                dk2 = diag_len_k2;

                if (diag_len > 0)
                    memset(curr, 0, (size_t)diag_len * sizeof(int32_t));
            }

            #pragma omp barrier

            thread_max[thread_id] = 0;

            #pragma omp for schedule(static)
            for (int t = 0; t < diag_len; t += 8) {
            int vector_end = t + 8;
            int can_vectorize = (vector_end <= diag_len);

            // At the two ends of the wavefront, predecessor ranges can be
            // shorter than the current diagonal. Use the scalar path there.
            int base_up = (i_start_local - 1) - i_start_k1_local + t;
            int base_left = i_start_local - i_start_k1_local + t;
            int base_diag = (i_start_local - 1) - i_start_k2_local + t;
            if (dk1 <= 0 || base_up < 0 || base_left < 0 ||
                base_up + 7 >= dk1 || base_left + 7 >= dk1 ||
                dk2 <= 0 || base_diag < 0 || base_diag + 7 >= dk2)
                can_vectorize = 0;

#if defined(__AVX2__)
            if (can_vectorize) {
                int32_t scores[8];
                for (int lane = 0; lane < 8; ++lane) {
                    int i = i_start_local + t + lane;
                    int j = k - i;
                    scores[lane] = (s1[i - 1] == s2[j - 1]) ? MATCH : MISMATCH;
                }

                // Build eight substitution scores, then perform the DP
                // additions and maximum operations in parallel.
                __m256i v_score = _mm256_set_epi32(
                    scores[7], scores[6], scores[5], scores[4],
                    scores[3], scores[2], scores[1], scores[0]);
                __m256i v_diag = _mm256_add_epi32(
                    _mm256_loadu_si256((const __m256i *)(prev2 + base_diag)), v_score);
                __m256i v_up = _mm256_add_epi32(
                    _mm256_loadu_si256((const __m256i *)(prev1 + base_up)),
                    _mm256_set1_epi32(GAP));
                __m256i v_left = _mm256_add_epi32(
                    _mm256_loadu_si256((const __m256i *)(prev1 + base_left)),
                    _mm256_set1_epi32(GAP));
                __m256i v_best = _mm256_max_epi32(v_diag, v_up);
                v_best = _mm256_max_epi32(v_best, v_left);
                v_best = _mm256_max_epi32(v_best, _mm256_setzero_si256());

                int32_t best_values[8];
                _mm256_storeu_si256((__m256i *)best_values, v_best);
                _mm256_storeu_si256((__m256i *)(curr + t), v_best);
                for (int lane = 0; lane < 8; ++lane)
                    if (best_values[lane] > thread_max[thread_id])
                        thread_max[thread_id] = best_values[lane];
                continue;
            }
#endif

            // Scalar fallback for boundary cells or builds without AVX2.
            int scalar_end = (vector_end < diag_len) ? vector_end : diag_len;
            for (int q = t; q < scalar_end; ++q) {
            int i = i_start_local + q; // 1-based
            int j = k - i;             // 1-based

            int idx_up   = (i - 1) - i_start_k1_local; // H[i-1][j] on diag k-1
            int idx_left = (i)     - i_start_k1_local; // H[i][j-1] on diag k-1
            int idx_diag = (i - 1) - i_start_k2_local; // H[i-1][j-1] on diag k-2

            int32_t diag_val = 0, up_val = 0, left_val = 0;

            if (dk2 > 0 && (unsigned)idx_diag < (unsigned)dk2)
                diag_val = prev2[idx_diag];
            if (dk1 > 0 && (unsigned)idx_up < (unsigned)dk1)
                up_val = prev1[idx_up];
            if (dk1 > 0 && (unsigned)idx_left < (unsigned)dk1)
                left_val = prev1[idx_left];

            int score = (s1[i-1] == s2[j-1]) ? MATCH : MISMATCH;
            int v_diag = diag_val + score;
            int v_up   = up_val + GAP;
            int v_left = left_val + GAP;

            int best = v_diag;
            if (v_up > best) best = v_up;
            if (v_left > best) best = v_left;
            if (best < 0) best = 0;

            curr[q] = best;
            if (best > thread_max[thread_id])
                thread_max[thread_id] = best;
            }
            }

            #pragma omp barrier
            #pragma omp single
            {
                int thread_count = omp_get_num_threads();
                for (int p = 0; p < thread_count; ++p)
                    if (thread_max[p] > global_max)
                        global_max = thread_max[p];

                int32_t *tmp = prev2;
                prev2 = prev1;
                prev1 = curr;
                curr = tmp;
            }
            #pragma omp barrier
        }
    }

    free(thread_max);
    free(block);
    return global_max;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <sequence_length>\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    srand(42);
    printf("Using OpenMP with %d threads\n", omp_get_num_procs()/2);

    char *a = malloc((size_t)N + 1);
    char *b = malloc((size_t)N + 1);
    if (!a || !b) { fprintf(stderr, "alloc fail\n"); return 1; }
    generate_sequence(a, N);
    generate_sequence(b, N);

    double start = omp_get_wtime();
    int score = smith_waterman_antidiag_simple(a, b, N, N);
    double end = omp_get_wtime();

    double elapsed = end - start;
    printf("N=%d  score=%d  time=%.6f s\n", N, score, elapsed);
    double gflops = (double)(10.0 * N * N) / (elapsed * 1e9);
    printf("Performance: %.2f GFLOPS\n", gflops);

    free(a); free(b);
    return 0;
}
