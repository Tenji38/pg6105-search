# pg6105-search

Programs for the paper "Pairs of lines in a hypothetical partial geometry
pg(6,10,5)" (in preparation).

The points of a pg(6,10,5) are the 91 edges of K14 and the lines are 143
perfect matchings of K14. The relation of two lines is the cycle type of
their union, a partition of 7. The programs below forbid one relation and
search for the 143 lines.

| Directory | Contents | Paper |
|---|---|---|
| `basic/` | Basic search with (6,1) forbidden | Table 2, Section 5 |
| `algorithmA/` | Search algorithm A | Table 2 |
| `algorithmB/` | Search algorithm B | Table 2 |
| `check/` | Check of the compatibility tables of algorithms A and B | Table 2 |
| `estimates/` | Knuth's estimates of the search size | Table 3, Section 6 |
| `nauty/` | One-factorizations of K12 without pairs of type 4 | Section 5 |
| `lp/` | Delsarte's linear programming bound | Proposition 6.1 |
| `logs/` | Output of the runs in Table 2 | Table 2 |
| `results/` | Output of the other computations | Table 3, Section 5, Proposition 6.1 |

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
Section 5 of the paper (see "One-factorizations of K12" below).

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

## Check of the compatibility tables

Algorithms A and B build their compatibility tables in the same way, so an
error there would affect both searches. The programs in `check/` check every
entry of these tables independently.

`check/make_checks.py` makes `check_A.c` and `check_B.c` from copies of
`algorithmA/search13_bit2_forbid2.c` and `algorithmB/search13_dyna2_forbid2.c`.
The copies build the lines and the table with the code of the search programs
and then call `check_table()` (in `check/check_table.inc`) instead of starting
the search. Only two lines are changed: the name of the log file and the call
of the search. `check_table()` does not use `rel_code()` or the edge masks of
the search programs. It checks the following:

1. every candidate is a perfect matching of K14;
2. the 945 candidates of each block are distinct, and the edges common to all
   of them are the item of the block given in the paper (Lemma 3.1 for
   algorithm A, the four stages for algorithm B); for algorithm A, all
   135,135 candidates are distinct;
3. every entry of the table: the entry for two candidates L and M must be 1
   if and only if L and M share at most one edge and their relation is not
   forbidden; the relation is computed from the cycle type of the permutation
   LM (perfect matchings are regarded as fixed-point-free involutions; a cycle
   of length 2k of the union of L and M gives two cycles of length k of LM);
4. for algorithm A: for every candidate, the number of perfect matchings in
   each relation with it is 2^7 7!/z_{2mu} (Table 1 of the paper).

    cd check
    mkdir -p ../results/check
    python3 make_checks.py
    gcc -O3 -march=native -fopenmp -o check_A check_A.c
    gcc -O3 -march=native -fopenmp -o check_B7 check_B.c -DFORBID_CODES=15
    gcc -O3 -march=native -fopenmp -o check_B9 check_B.c
    ./check_A  > ../results/check/check_A_output.txt
    ./check_B7 > ../results/check/check_B7_output.txt
    ./check_B9 > ../results/check/check_B9_output.txt

`check_A` checks the table of algorithm A with (4,2,1) forbidden, and
`check_B7` and `check_B9` check the tables of algorithm B with (7) and with
(4,2,1) forbidden. Each output must end with `result: OK`. The programs need
about 2.5 GB (`check_A`) and 3.7 GB (`check_B7`, `check_B9`) of memory, like
the search programs, and use all cores through OpenMP (without `-fopenmp`
they use one core). With 2 cores, a run took about 8 minutes (`check_A`) or
14 minutes (`check_B7`, `check_B9`), including the construction of the table.
The programs also append their output to `check_A_log.txt` and
`check_B_log.txt`. The environment variables `CK_FLIP` and `CK_ROWS` are only
for testing the check itself (they change one entry of the table or check
only some rows, and the result is then reported as `ERROR`).

## Logs of the searches

`logs/` contains the complete output of the runs in Table 2 of the paper,
as written by the programs above. `basic_forbid61_log.txt` was saved through
Windows, so its line endings are CRLF and the spaces at the ends of the lines
were removed; otherwise it is the output of the program.

| File | Program | Forbidden | Table 2 |
|---|---|---|---|
| `basic_forbid61_log.txt` | basic search | (6,1) | first row |
| `algorithmA_forbid421_log.txt` | Algorithm A | (4,2,1) | second row |
| `algorithmB_forbid7_forbid421_log.txt` | Algorithm B | (7), then (4,2,1) (two runs) | fourth and third rows |

Each log ends with the total number of recursive calls and the total time.
The periodic lines show the current branch (the candidate chosen in each
block) every 100,000 calls (basic search), 10,000,000 calls (Algorithm A), and
1,000,000 calls (Algorithm B), so a new run can be compared with a log at the
same number of calls.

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

`knuth_A.c` and `knuth_B.c` are the files that produced the results in
`results/estimates/`. Some details of these files are left from their
development:

- The header comments give the file names used during development
  (`knuth_time_A_v1_20261126.c`, `knuth_time_B_v1_20261126.c`) and old build
  commands. Use `run_estimates.sh` instead.
- The programs also append the first lines of their output to
  `kAt_log.txt` and `knuthB_log.txt`.
- In the output of `knuth_B.c`, the time is measured on the computer that
  runs the program; the label "(sandbox-equivalent single node work)" has no
  meaning. The line starting with `depth11` shows `-nan` if no probe reaches
  the 11th line, as with (7) forbidden.
- `knuth_A.c` fixes L1 in relation (6,1) with L0, so it cannot be used with
  code 11. (`run_estimates.sh` does not use code 11.)

## One-factorizations of K12

The 11 lines through 01 completed by the basic search give one-factorizations
of K12 on the vertices 2,...,D that contain the one-factor
{23,45,67,89,AB,CD} and have no two factors whose union is a Hamiltonian
cycle (pairs of type 4).

`nauty/search13_forbid61_dump.c` is `basic/search13_forbid61.c` with one
addition: each time the 11 lines through 01 are completed, it writes them to
a file. The search is unchanged, and the program prints the same output as
the basic search (2,782,441 calls, 26,112 completions).

    cd nauty
    gcc -O3 -march=native -o search13_forbid61_dump search13_forbid61_dump.c
    ./search13_forbid61_dump pencil01.txt > search13_forbid61_dump_output.txt

This takes about 5 minutes and writes `pencil01.txt` (26,112 lines, about
6 MB). Each line is one completion, written as 77 edges in hexadecimal
(11 lines of 7 edges, for example `01 23 45 67 89 AB CD 01 24 ...`).

`nauty/k12_type4free_nauty.py` classifies these one-factorizations up to
isomorphism with nauty and describes each class. With `--input`, it reads
the file written by the search. Without it, it enumerates the
one-factorizations itself, independently of the search.

    pip install pynauty
    python3 k12_type4free_nauty.py --input pencil01.txt
    python3 k12_type4free_nauty.py

Expected output (both runs): 26,112 one-factorizations in two classes, and
the size of each class is 12!/(945 |Aut|). The class with an automorphism
group of order 660 has 768 members; the group is doubly transitive on the
vertices, and the union of any two factors is two cycles of length 6. The
class with an automorphism group of order 20 has 25,344 members; the orbits
of the group on the vertices have sizes 1, 1, 5, 5. Each run takes one or
two minutes.

## Linear programming bound

`lp/delsarte_lp.py` builds the association scheme of the perfect matchings
of K14, computes its eigenvalues, and solves Delsarte's linear program for
the lines of a pg(6,10,5).

    pip install numpy scipy    (SciPy 1.7 or later)
    python3 lp/delsarte_lp.py

Expected output: the bound is 143; it stays 143 if any one or any two of
a(6,1), a(4,2,1), a(7) are set to 0, and if any one of the other five
variables is set to 0; it is 2678/21 = 127.523810 if a(6,1), a(4,2,1), a(7)
are all 0. These values are checked in exact arithmetic with rational primal
and dual solutions. The program also checks a certificate for the bound 143:
the inequalities of the eigenspaces of dimensions 77, 637, and 1365, with the
multipliers 649/27, 1040/27, and 715/9, add up to 142 - (sum of all a) >= 0.
The program stops with an error if a linear program is not solved to
optimality. The run takes a few seconds.

Tested with Python 3.8.10, NumPy 1.24.4, and SciPy 1.10.1 on WSL 2
(Ubuntu 20.04).

## Results

`results/` contains the output of the computations other than the searches
in Table 2, run on the computer of Table 2 (Intel Core i7-1165G7,
WSL 2 (Ubuntu 20.04)).

| File | Command | Paper |
|---|---|---|
| `results/estimates/out_A_<code>.txt`, `out_B_<code>.txt` | `bash run_estimates.sh` | Table 3 |
| `results/estimates/run_estimates_output.txt` | `bash run_estimates.sh` (screen output) | Table 3 |
| `results/nauty/search13_forbid61_dump_output.txt` | `./search13_forbid61_dump pencil01.txt` | Section 5 |
| `results/nauty/k12_type4free_nauty_input_output.txt` | `python3 k12_type4free_nauty.py --input pencil01.txt` | Section 5 |
| `results/nauty/k12_type4free_nauty_output.txt` | `python3 k12_type4free_nauty.py` | Section 5 |
| `results/lp/delsarte_lp_output.txt` | `python3 lp/delsarte_lp.py` | Proposition 6.1 |
| `results/check/check_A_output.txt` | `./check_A` (in `check/`) | Table 2 |
| `results/check/check_B7_output.txt` | `./check_B7` (in `check/`) | Table 2 |
| `results/check/check_B9_output.txt` | `./check_B9` (in `check/`) | Table 2 |

In `out_A_<code>.txt` and `out_B_<code>.txt`, `<code>` is the relation code
of the forbidden relation (0: none). Software: GCC 14.3.0; Python 3.8.10 with
NumPy 1.24.4, SciPy 1.10.1, and pynauty 2.8.8.1. The times in the output
depend on the computer, and the estimates are random.
`results/lp/delsarte_lp_output.txt` was saved through Windows and has CRLF
line endings.

## Use of generative AI

The author designed the basic search and wrote `basic/search13_forbid61.c`;
its output was later changed with Claude (Anthropic). Algorithm A was
developed with Gemini (Google): Gemini proposed the use of forward checking
and rewrote the basic search with bit operations, and the fixing of L1 is due
to the author. The author designed Algorithm B and wrote a detailed
specification of it, from which Gemini wrote
`algorithmB/search13_dyna2_forbid2.c`. The author revised the programs of
Algorithms A and B several times. The other programs and scripts
(`estimates/`, `nauty/`, `lp/`, `check/`) and this README were written with
Claude.
Several versions of both tools were used. The author ran all computations
and checked the results as described in Section 5 of the paper.

## License

MIT License (see `LICENSE`).
