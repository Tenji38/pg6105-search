# pg6105-search

Programs for the paper "On the geometricity of the complement of the
triangular graph T(14)" (in preparation).

The points of a pg(6,10,5) are the 91 edges of K14 and the lines are 143
perfect matchings of K14. The relation of two lines is the cycle type of
their union, a partition of 7. The programs below forbid one relation and
search for the 143 lines.

| Directory | Contents | Paper |
|---|---|---|
| `basic/` | Basic search with (6,1) forbidden | Table 2, Section 5 |
| `algorithmA/` | Search algorithm A | Table 2 |
| `algorithmB/` | Search algorithm B | Table 2 |
| `estimates/` | Knuth's estimates of the search size | Table 3, Section 6 |
| `lp/` | Delsarte's linear programming bound | Proposition 6.1 |

Relation codes: 8 = (2,2,2,1), 9 = (4,2,1), 10 = (3,3,1), 11 = (6,1),
12 = (3,2,2), 13 = (5,2), 14 = (4,3), 15 = (7).

## Basic search

`basic/search13_forbid61.c`

Compile:

    gcc -O3 -march=native -o search13_forbid61 search13_forbid61.c

The relation (6,1) is forbidden in the program; there is no compile-time
option. Only the first line L0 is fixed, and the blocks are filled in a fixed
order without forward checking. The program needs less than 10 MB of memory
and prints to the screen only.

The program also counts how many times the 11 lines through the point 01
were completed. These are the one-factorizations of K12 classified in
Section 5 of the paper.

Result (Intel Core i7-1165G7, WSL 2 (Ubuntu 20.04), GCC 14.3.0, one thread):

| Forbidden | Result | Recursive calls | Max. lines | Time (s) |
|---|---|---|---|---|
| (6,1) | no solution | 2,782,441 | 19 | 268 |

The 11 lines through 01 were completed 26,112 times.

## Algorithm A

`algorithmA/search13_bit2_forbid2.c`

Compile (GCC 14 or later):

    gcc -O3 -march=native -o search13_bit2_forbid2 search13_bit2_forbid2.c

The forbidden relations are set at compile time (default: code 9 = (4,2,1)):

    gcc -O3 -march=native -DFORBID_CODES="9" -o search13_bit2_forbid2 search13_bit2_forbid2.c

The program needs about 2.5 GB of memory. The output is also appended to
`search13_bit2_forbid2_log.txt`.

Result (Intel Core i7-1165G7, WSL 2 (Ubuntu 20.04), GCC 14.3.0, one thread):

| Forbidden | Result | Recursive calls | Max. lines | Time (s) |
|---|---|---|---|---|
| (4,2,1) | no solution | 48,388,599,531 | 23 | 162,118 |

## Algorithm B

`algorithmB/search13_dyna2_forbid2.c`

Compile (GCC 14 or later):

    gcc -O3 -march=native -o search13_dyna2_forbid2 search13_dyna2_forbid2.c

The forbidden relations are set at compile time in the same way as for
Algorithm A (default: code 9 = (4,2,1)). For example, to forbid (7):

    gcc -O3 -march=native -DFORBID_CODES="15" -o search13_dyna2_forbid2 search13_dyna2_forbid2.c

The first line L0 is fixed, and the program chooses the second line L1:
candidate #124 of the second block, which is in relation (6,1) with L0
(if (6,1) is forbidden, candidate #109, which is in relation (3,3,1) with L0).
The program needs about 3.7 GB of memory. The output is also appended to
`search13_dyna2_forbid_log.txt`.

Results (Intel Core i7-1165G7, WSL 2 (Ubuntu 20.04), GCC 14.3.0, one thread):

| Forbidden | Result | Recursive calls | Max. lines | Time (s) |
|---|---|---|---|---|
| (4,2,1) | no solution | 28,478,730,115 | 23 | 199,643 |
| (7) | no solution | 488,152,567 | 9 | 17,800 |

## Estimates of the search size

`estimates/knuth_A.c` and `estimates/knuth_B.c` estimate the number of
recursive calls of Algorithms A and B with Knuth's method, with L0 and L1
fixed. Each probe repeats the node generation of the search program.

    cd estimates
    bash run_estimates.sh

This builds one program for each forbidden relation, runs them one after
another (about 70 minutes), and prints the table with
`summarize_estimates.py`. It needs GCC 14 or later, OpenMP, an x86-64 CPU
with SSSE3, and about 4 GB of memory. If `gcc` is older, set the compiler
with `CC`, for example `CC=gcc-14 bash run_estimates.sh`. The number of
threads and the probe times can be changed with `THREADS` (default 2) and
`SCALE` (default 1).

The probes are split into ten batches. If the largest and the smallest batch
means differ by more than a factor of 2, the estimate is marked. The
estimates are random, so repeated runs give slightly different values.

`knuth_A.c` and `knuth_B.c` are the files that produced the outputs in
`results/estimates/` (Table 3). Their header comments still use the names of
the files during development (`knuth_time_A_v1_20261126.c`,
`knuth_time_B_v1_20261126.c`); use `run_estimates.sh` to build and run them.
The programs also append their output to `kAt_log.txt` and `knuthB_log.txt`.
`knuth_A.c` assumes that (6,1) is not forbidden, since L1 is fixed.

## Linear programming bound

`lp/delsarte_lp.py` builds the association scheme of the perfect matchings
of K14, computes its eigenvalues, and solves Delsarte's linear program for
the lines of a pg(6,10,5).

    pip install numpy scipy
    python3 lp/delsarte_lp.py

Expected output: the bound is 143; it stays 143 if any one of a(6,1),
a(4,2,1), a(7) is set to 0; it is 127.523810 if all three are 0.
The program stops with an error if a linear program is not solved to
optimality. The run takes a few seconds.

Tested with Python 3.8.10, NumPy 1.24.4, and SciPy 1.10.1 on WSL 2
(Ubuntu 20.04).

## License

MIT License (see `LICENSE`).
