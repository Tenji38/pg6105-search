# pg6105-search

Search programs for the paper "On the geometricity of the complement of the
triangular graph T(14)" (in preparation).

## Algorithm A

`algorithmA/search13_bit2_forbid2.c`

Compile (GCC 14 or later):

    gcc -O3 -march=native -o search13_bit2_forbid2 search13_bit2_forbid2.c

The forbidden relations are set at compile time (default: code 9 = (4,2,1)):

    gcc -O3 -march=native -DFORBID_CODES="9" -o search13_bit2_forbid2 search13_bit2_forbid2.c

The program needs about 2.5 GB of memory. The output is also appended to
`search13_bit2_forbid2_log.txt`.

Result with (4,2,1) forbidden: no solution, 48,388,599,531 recursive calls,
at most 23 lines. Intel Core i7-1165G7, WSL 2 (Ubuntu 20.04), GCC 14.3.0,
one thread, 162,118 s.
