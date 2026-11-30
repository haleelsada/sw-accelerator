# Smith–Waterman Anti-Diagonal Accelerator — Viva Notes

## 1. Project objective

This project implements the Smith–Waterman algorithm for finding the best **local alignment** between two biological sequences. The main objective is to preserve the exact dynamic-programming result while improving execution time using systems-level optimizations:

- anti-diagonal (wavefront) traversal;
- rolling buffers instead of the complete DP matrix;
- cache-friendly contiguous storage;
- 64-byte aligned allocation;
- compiler optimization and native instruction tuning;
- OpenMP parallelism over independent cells of an anti-diagonal.

The current optimized implementation generates two reproducible random DNA-like sequences over `{A, C, G, T}`, computes the maximum local-alignment score, measures wall-clock time, and estimates performance in GFLOPS.

## 2. Smith–Waterman theory

Smith–Waterman is a dynamic-programming algorithm for **local sequence alignment**. Unlike global alignment, it is allowed to start and end anywhere in the two sequences. This makes it useful for finding the most similar subsequences rather than forcing the complete sequences to align.

Let `H[i][j]` be the best local-alignment score for prefixes `s1[0..i-1]` and `s2[0..j-1]`. The boundary conditions are:

```text
H[0][j] = 0
H[i][0] = 0
```

For every `i >= 1` and `j >= 1`:

```text
H[i][j] = max(
    0,
    H[i-1][j-1] + substitution_score(s1[i-1], s2[j-1]),
    H[i-1][j]   + GAP,       // deletion
    H[i][j-1]   + GAP        // insertion
)
```

The scoring constants used in both C Smith–Waterman implementations are:

```text
match    = +2
mismatch = -1
gap      = -2
```

The final answer is not necessarily `H[len1][len2]`. It is the largest value anywhere in the DP table:

```text
best_score = max(H[i][j])
```

The `0` term is the key local-alignment feature: when all possible extensions are harmful, the alignment is restarted at that cell.

## 3. Baseline workflow

The scalar C baseline in `baseline/sw_baseline.c` follows the conventional row-major DP method:

1. Seed the random generator with `42`.
2. Generate two DNA sequences of length `N`.
3. Allocate an `(N+1) x (N+1)` table and initialize it to zero.
4. Visit cells in increasing row and column order.
5. Compute the diagonal, up, and left candidates using the recurrence above.
6. Store the maximum of those candidates and zero in `H[i][j]`.
7. Track the largest score seen in the table.
8. Free the complete table and report the score and CPU time.

For sequences of lengths `len1` and `len2`, the baseline has:

- time complexity: `O(len1 * len2)`;
- space complexity: `O(len1 * len2)`;
- approximately one DP-cell computation per pair of sequence positions.

The full table is straightforward and useful as a correctness reference, but it consumes substantial memory and has poor scalability if every cell must be retained.

The Smith–Waterman reference is the C program in `baseline/sw_baseline.c`, which can be compiled separately, for example:

```bash
gcc -O2 -o /tmp/sw_baseline baseline/sw_baseline.c
/tmp/sw_baseline 1000
```

## 4. Optimized workflow

The optimized implementation is in `optimized/sw_opt.c`.

### 4.1 Anti-diagonal traversal

Cells with the same value of `k = i + j` form an anti-diagonal. A cell on diagonal `k` depends only on:

- the diagonal `k-1` for the up and left values;
- the diagonal `k-2` for the diagonal value.

Consequently, after diagonals `k-1` and `k-2` have been completed, all cells on diagonal `k` can be computed independently. The traversal has a wavefront shape:

```text
diagonal k-2  ->  diagonal k-1  ->  diagonal k
```

This exposes parallelism without changing the recurrence. The first and last diagonals are short, while the middle diagonals contain most of the work.

### 4.2 Rolling diagonal buffers

The optimized version does not allocate the complete `H` matrix. It allocates one contiguous block containing three arrays:

```text
prev2 = diagonal k-2
prev1 = diagonal k-1
curr  = diagonal k
```

After a diagonal is computed, the three pointers are rotated. Thus, storage is proportional to the largest diagonal rather than to `N²`:

- optimized space complexity: `O(min(len1, len2))`;
- time complexity remains: `O(len1 * len2)`.

Only the part of `curr` that will be written is cleared, avoiding unnecessary initialization of the entire buffer on every iteration.

### 4.3 Cache and memory optimizations

The optimized program also improves how data is stored and accessed. This matters because a processor is much faster at using data that is already nearby than at repeatedly fetching data from main memory.

#### Contiguous memory and cache locality

The three diagonal arrays are placed next to one another in one continuous memory block. A processor has a small, fast memory area called **cache**. When the processor reads one value, it usually loads nearby values into the cache as well. Since the DP values are stored compactly and accessed in a regular pattern, more of the required data is likely to be found in this fast cache.

This property is called **cache locality**. It reduces waiting time for memory and is especially useful inside the innermost loop, which executes approximately `N²` times.

#### 64-byte alignment

The code uses `posix_memalign` to start the allocated block at a 64-byte memory boundary. A **memory alignment** is simply a rule about where an object begins in memory. A 64-byte boundary is commonly related to the size of a processor cache line, so aligned data can be loaded efficiently and predictably.

Alignment does not change the Smith–Waterman result. It is a low-level performance preparation that can help ordinary compiled code and is particularly useful if vector instructions are added later.

#### Reusing memory

The program rotates the pointers `prev2`, `prev1`, and `curr` after each diagonal. It does not allocate and release new arrays for every diagonal. Reusing the same memory avoids allocation overhead and keeps the working data small.

#### Avoiding unnecessary initialization

Before calculating a diagonal, the program clears only the part of `curr` that it will overwrite. Clearing the entire allocated block every time would perform extra memory operations without contributing to the answer.

### 4.4 Compiler optimizations

The `Makefile` compiles the optimized program with:

```text
-O3 -march=native -mtune=native -funroll-loops -DNDEBUG
```

These options mean:

- `-O3`: asks GCC to apply aggressive safe optimizations, such as removing unnecessary work and improving loops;
- `-march=native`: allows instructions supported by the current processor;
- `-mtune=native`: arranges generated code for the current processor's performance characteristics;
- `-funroll-loops`: may repeat the body of a loop several times so that loop-control checks happen less often;
- `-DNDEBUG`: disables C `assert` checks, although this project does not rely heavily on assertions.

These options optimize the machine code produced by the compiler. They do not change the algorithm or its result.

### 4.5 SIMD and AVX2

Most ordinary instructions operate on one number at a time. **SIMD**, meaning *Single Instruction, Multiple Data*, allows one instruction to operate on several numbers together. For example, one SIMD instruction might add eight integer values in parallel instead of adding them one by one.

**AVX2** and **AVX-512** are families of SIMD instruction sets supported by some processors. AVX-512 can use wider registers than AVX2, but support depends on the processor.

This project explicitly uses **AVX2** in the optimized DP loop. The `Makefile` contains `-mavx2`, and the source uses Intel intrinsic functions such as `_mm256_add_epi32` and `_mm256_max_epi32`. The `__m256i` type stores eight 32-bit integers in one 256-bit register. Therefore, eight DP cells can perform their additions and maximum comparisons together.

For each group of eight cells, the AVX2 path:

1. creates eight match or mismatch scores;
2. loads eight values from the previous two diagonals;
3. adds the substitution or gap scores in parallel;
4. finds the maximum of the diagonal, insertion, and deletion candidates in parallel;
5. compares the results with zero to implement the local-alignment restart rule;
6. stores eight results back into the current diagonal buffer.

The character comparison that decides match versus mismatch is still prepared lane by lane in C. The arithmetic and maximum operations on the DP values are the parts handled together by AVX2.

The first and last parts of an anti-diagonal may not have eight valid predecessor values in all three input buffers. The implementation detects these boundary cases and uses the scalar code for them. This prevents out-of-range memory access while allowing the wide middle portion of a diagonal to use AVX2.

AVX2 support is required to run the binary produced by the current `Makefile`. On a processor without AVX2, the program should be compiled without `-mavx2` and the scalar fallback in the source will be used. The current test machine supports AVX2.

### 4.6 OpenMP parallelism

**OpenMP** is a programming interface that makes it easier to use multiple CPU cores from a C or C++ program. A CPU core is an independent processing unit. With one core, loop iterations are handled one after another. With multiple cores, independent iterations can be divided among several workers called **threads**.

The optimized code uses this directive:

```c
#pragma omp parallel for schedule(static) reduction(max: global_max)
```

This directive tells OpenMP to:

1. create a group of worker threads;
2. divide the iterations of the following `for` loop among them;
3. use a static division, so each thread receives a relatively fixed portion of the work;
4. safely combine the threads' local maximum values at the end.

For example, if one anti-diagonal has 1,000 cells and four threads are available, each thread can calculate roughly 250 different cells. This is safe because cells on the same anti-diagonal do not depend on one another. They only read the two already-completed diagonals and write to different positions in `curr`.

The word **reduction** is important here. Every thread needs to track the largest score it encountered. At the end, OpenMP compares those local maximum values and produces one final `global_max`. Without this protection, multiple threads updating the same variable could cause a race condition and an incorrect result.

The code uses one thread when `len1 <= 8000`. Small inputs have short anti-diagonals, so starting and coordinating several threads may cost more time than the actual calculation. When `len1 > 8000`, it selects half of the available processors, attempting to obtain parallel speedup while leaving some processor capacity for other work.

The `P` argument accepted by `run.sh` is currently not used to control the optimized C program. The optimized program chooses its thread count internally.

### 4.7 Why the optimized workflow is still mathematically the same

The optimizations change the order and storage of the calculations, not the recurrence:

1. The program selects the next anti-diagonal.
2. It reads the required values from the previous two diagonals.
3. It applies the same match, mismatch, gap, and zero-reset rules as the baseline.
4. It stores the result in the current diagonal.
5. It updates the largest score found so far.
6. It rotates the three buffers and continues.

Therefore, the optimized program should return the same score as the scalar C baseline for the same input sequences and scoring parameters.

## 5. Build and run workflow

Build the optimized binary:

```bash
make
```

Run the optimized implementation:

```bash
bash run.sh optimized 1000 8
```

The output contains:

```text
Using OpenMP with <thread-count> threads
N=<length> score=<maximum-local-alignment-score> time=<seconds> s
Performance: <value> GFLOPS
```

The supplied `run.sh` is not executable in the current checkout, so use `bash run.sh ...` unless execute permission is restored.

## 6. Expected results

For the same two input sequences and the same scoring constants, the optimized C implementation should return exactly the same maximum score as the scalar C baseline. The traversal order and storage layout change, but the recurrence does not.

For random DNA sequences, the exact score depends on `N` and the random generator implementation, so a fixed score should not be promised for every platform. With the current seed and generator, a small validation run produced:

```text
N=100  score=41
```

The optimized version should generally be faster for sufficiently large inputs because it uses less memory, accesses data more regularly, and can share wide anti-diagonals between CPU cores. The speedup is not expected to be constant for every input size. For small inputs, the baseline may appear competitive because OpenMP setup and thread coordination can cost more time than the saved computation.

The program reports performance in **GFLOPS**, or *billions of floating-point operations per second*. In this project, the DP calculations actually use integers, so GFLOPS is only a convenient approximate throughput unit rather than a precise count of floating-point instructions.

The estimate assumes approximately `10 * N * N` elementary operations:

```text
GFLOPS = (10 * N * N) / (elapsed_seconds * 10^9)
```

The time measurement is also affected by the processor, compiler, operating-system scheduling, number of threads, and system load. Therefore, GFLOPS should mainly be used to compare two versions on the same machine under similar conditions.

## 7. Correctness argument

The optimized algorithm is correct because:

1. Every valid DP cell `(i, j)` belongs to exactly one anti-diagonal `i+j=k`.
2. Its diagonal predecessor belongs to `k-2`, and its up and left predecessors belong to `k-1`.
3. Those predecessor diagonals are completed before diagonal `k` starts.
4. Therefore, cells within diagonal `k` are independent and may be computed by different threads or grouped into independent AVX2 lanes.
5. Each scalar or AVX2 calculation uses the same recurrence as the baseline.
6. The maximum values from all threads and all diagonals are combined.
7. The final value is therefore the same Smith–Waterman local-alignment score that the full-table method would produce.

## 8. Limitations and possible improvements

- The current optimized program generates reproducible random sequences internally rather than accepting FASTA or user-provided sequences.
- It returns only the best score, not the aligned subsequences. Recovering the alignment would require traceback information or a second pass.
- The scoring model uses a constant gap penalty; affine gap penalties would require additional DP states.
- The OpenMP thread team is now persistent, but threads still synchronize at every anti-diagonal. A threshold that keeps short edge diagonals serial could reduce this barrier overhead further.
- The OpenMP thread count is hard-coded from available processors for large inputs; a command-line or environment-controlled setting would make benchmarking more reproducible.
- `run.sh baseline` now calls the scalar C baseline. The unused `baseline/sw_baseline.py` remains a NumPy matrix-multiplication benchmark and should not be used for a Smith–Waterman speedup comparison.
- AVX2 is now used for groups of eight middle-diagonal cells; wider AVX-512 support and more extensive vectorization could provide additional speedups, although dependencies across anti-diagonals must still be respected.

## 9. Likely viva questions

**Why is Smith–Waterman called a local alignment algorithm?**  
Because every cell can restart at zero, and the result is the maximum cell anywhere in the table rather than a forced alignment of both complete sequences.

**Why can an anti-diagonal be parallelized?**  
All cells on one anti-diagonal depend only on earlier anti-diagonals, not on another cell on the same anti-diagonal.

**Why are two previous diagonals sufficient?**  
The diagonal, up, and left transitions come from `k-2` and `k-1`; no older diagonal is referenced.

**What is the main memory benefit?**  
The full `N x N` table is replaced by three buffers whose size is proportional to the longest diagonal, reducing space from `O(N²)` to `O(N)` for equal-length sequences.

**Why might parallel execution be slower for small `N`?**  
Thread creation, scheduling, synchronization, and reduction overhead can be larger than the DP work.

**Does 64-byte alignment automatically make the code SIMD-accelerated?**  
No. It makes aligned access possible, but explicit compiler vectorization or SIMD intrinsics are still needed to guarantee SIMD execution.

**How should the optimized result be validated?**  
Run the optimized and scalar C implementations on identical sequences and scoring parameters, then compare their maximum scores. For a stronger test, include empty sequences, length-one sequences, identical sequences, completely different sequences, and random sequences.
