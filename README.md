# Smith–Waterman Anti-Diagonal Accelerator

This project implements the Smith–Waterman local sequence-alignment algorithm in C. It contains both a conventional scalar baseline and an optimized anti-diagonal implementation.

## Algorithm

For sequences `s1` and `s2`, Smith–Waterman computes a dynamic-programming table using:

```text
H[i][j] = max(
    0,
    H[i-1][j-1] + match_or_mismatch,
    H[i-1][j]   + gap,
    H[i][j-1]   + gap
)
```

The scoring values are:

```text
match    = +2
mismatch = -1
gap      = -2
```

The maximum value in the table is the best local-alignment score.

## Implementations

### Baseline: `baseline/sw_baseline.c`

The baseline uses the usual row-by-row dynamic-programming table. It stores all `(N+1) × (N+1)` scores.

- **Time complexity:** `O(N²)`
- **Space complexity:** `O(N²)`
- Simple scalar reference implementation for correctness comparison

### Optimized: `optimized/sw_opt.c`

The optimized version produces the same type of score while reducing memory usage and increasing parallelism.

- **Anti-diagonal traversal:** cells with the same `i + j` value are processed together. Cells on one anti-diagonal depend only on the previous two anti-diagonals, so they can be calculated independently.
- **Rolling buffers:** only three diagonal buffers are stored: the previous-previous diagonal, the previous diagonal, and the current workspace. The buffers are rotated and reused after every diagonal.
- **Reduced memory usage:** space complexity decreases from `O(N²)` to `O(N)` for equal-length sequences.
- **64-byte aligned allocation:** the diagonal buffers start at aligned memory addresses, which supports efficient cache access and SIMD/vector operations.
- **AVX2 vectorization:** groups of eight 32-bit DP values are processed together using 256-bit AVX2 registers. The vector path performs score additions and maximum comparisons in parallel. Boundary cells use a scalar fallback.
- **OpenMP parallelism:** for sufficiently large inputs, independent cells of an anti-diagonal are divided among CPU threads. Small inputs use one thread to avoid thread-management overhead.
- **Compiler optimization:** the optimized build uses `-O3`, `-march=native`, `-mtune=native`, `-mavx2`, and loop optimizations.

AVX2 is explicitly enabled by the Makefile, so the optimized binary should be run on a processor supporting AVX2. The source retains a scalar fallback when compiled without AVX2, but the standard Makefile build targets AVX2-capable systems.

## Build

Compile both implementations:

```bash
make
```

This creates:

```text
baseline/sw_baseline
optimized/sw_opt
```

Remove the generated binaries with:

```bash
make clean
```

## Run

Run the scalar baseline:

```bash
bash run.sh baseline 1000
```

Run the optimized implementation:

```bash
bash run.sh optimized 1000
```

The third argument is accepted by `run.sh` for compatibility, but the optimized C program currently chooses its thread count internally. It uses one thread for smaller inputs and half of the available processors when `N > 8000`.

The optimized output reports the score, execution time, and an estimated GFLOPS value:

```text
Using OpenMP with 6 threads
N=1000  score=450  time=0.004505 s
Performance: 2.22 GFLOPS
```

## Expected comparison

Both implementations perform `O(N²)` DP work. The optimized implementation is expected to use much less memory and generally run faster for large sequences because it:

1. keeps only three diagonals in memory;
2. accesses compact, cache-friendly buffers;
3. processes groups of eight integer values with AVX2;
4. distributes independent work across CPU threads for large inputs.

For small inputs, the baseline can be as fast as or faster than the optimized version because OpenMP synchronization, AVX2 setup, and buffer-management overhead are significant compared with the small amount of DP work. On one fair `N=10000` test, both versions returned `4504`; the baseline took approximately `0.397 s` and the optimized version took `0.912 s`. This shows that the current persistent OpenMP implementation is correct but still has substantial anti-diagonal synchronization overhead. Timings vary with processor load, compiler, operating-system scheduling, and input size, so benchmarks should be repeated several times on the same machine.

Both programs now use the same seed and the same `rand() % 4` sequence-generation method, so their generated inputs and scores are directly comparable for the same `N`.

## Limitations

- Sequences are generated internally rather than read from FASTA files.
- The program returns the best score but does not reconstruct the aligned subsequences.
- The implementation uses a constant gap penalty rather than affine gap penalties.
- The reported GFLOPS is an approximate throughput indicator; the DP values are integers rather than floating-point values.

## License

MIT License.
