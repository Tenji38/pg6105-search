/*
 * check_table.inc  --  Independent check of the compatibility table C
 *
 * This file is appended by make_checks.py to a copy of a search program
 * (algorithm A or algorithm B).  The copy builds the lines (PART) and the table C
 * with its own code, exactly as in the search, and then calls check_table(C, nb)
 * instead of starting the search.  The check does not use rel_code(), the edge
 * masks L, or the codes of the search program except forbid_list.
 *
 * What is checked
 *   1. Every candidate is a perfect matching of K_14 (a fixed-point-free involution).
 *   2. The 945 candidates of each block are distinct, and the edges common to all of
 *      them are exactly two disjoint edges (the item of the block).  These items are
 *      compared with the blocks described in the paper (Lemma 3.1 for algorithm A,
 *      the four stages of algorithm B).
 *      For algorithm A, the 143 x 945 candidates are also distinct, so the blocks
 *      partition the set of all 135135 perfect matchings.
 *   3. Every entry of C.  For two candidates a and b, the relation is computed from
 *      the cycle type of the permutation a*b (a after b): a cycle of length 2k of the
 *      union of a and b gives two cycles of length k of a*b, and a common edge gives
 *      two fixed points.  The entry must be 1 if and only if a and b share at most
 *      one edge and their relation is not forbidden.
 *   4. For algorithm A (where the columns are all perfect matchings, each once):
 *      for every candidate, the number of perfect matchings in each relation with it
 *      is 2^7 7! / z_{2mu}, where z_{2mu} = prod_i (2i)^{m_i} m_i! (Table 1 of the paper).
 *
 * The forbidden relations are taken from forbid_list (codes 8-15) with the meaning
 * given in the comments of the search programs:
 *   8 = (2,2,2,1), 9 = (4,2,1), 10 = (3,3,1), 11 = (6,1),
 *   12 = (3,2,2), 13 = (5,2), 14 = (4,3), 15 = (7).
 */

#ifdef _OPENMP
#include <omp.h>
#endif

/* A partition of 7 is stored as m[1..7] (m[k] = number of parts equal to k)
   and encoded as key = sum_k m[k] * 8^(k-1) (< 8^7). */
#define CK_NKEY (1 << 21)
static unsigned char ck_index[CK_NKEY];   /* key -> index of the partition (0..14), 255 otherwise */
static unsigned char ck_forbid[CK_NKEY];  /* key -> 1 if the relation is forbidden */
static int ck_nparts = 0;
static int ck_key[15];
static long ck_expected[15];
static char ck_name[15][32];

static int ck_key_of(const int m[8]){
  int key = 0;
  for (int k = 7; k >= 1; k--) key = key * 8 + m[k];
  return key;
}

static void ck_name_of(const int m[8], char *s){
  int n = 0;
  n += sprintf(s + n, "(");
  int first = 1;
  for (int k = 7; k >= 1; k--)
    for (int t = 0; t < m[k]; t++){ n += sprintf(s + n, first ? "%d" : ",%d", k); first = 0; }
  sprintf(s + n, ")");
}

/* enumerate the partitions of 7 and compute 2^7 7! / z_{2mu} */
static void ck_enum(int rest, int maxpart, int m[8]){
  if (rest == 0){
    long z = 1;
    for (int k = 1; k <= 7; k++){
      for (int t = 0; t < m[k]; t++) z *= 2 * k;
      for (int t = 2; t <= m[k]; t++) z *= t;
    }
    ck_key[ck_nparts] = ck_key_of(m);
    ck_expected[ck_nparts] = 128L * 5040L / z;
    ck_name_of(m, ck_name[ck_nparts]);
    ck_index[ck_key[ck_nparts]] = (unsigned char)ck_nparts;
    ck_nparts++;
    return;
  }
  for (int k = (rest < maxpart ? rest : maxpart); k >= 1; k--){
    m[k]++; ck_enum(rest - k, k, m); m[k]--;
  }
}

/* relation of two perfect matchings from the cycle type of a*b; returns the key,
   and sets *shared to the number of common edges */
static inline int ck_relation(const signed char *a, const signed char *b, int *shared){
  int p[14], c[8] = {0,0,0,0,0,0,0,0}, seen = 0;
  for (int x = 0; x < 14; x++) p[x] = a[(int)b[x]];
  for (int s = 0; s < 14; s++){
    if (seen >> s & 1) continue;
    int len = 0, x = s;
    do { seen |= 1 << x; x = p[x]; len++; } while (x != s);
    c[len]++;
  }
  int m[8];
  for (int k = 0; k < 8; k++) m[k] = c[k] / 2;   /* c[k] is even */
  *shared = m[1];
  return ck_key_of(m);
}

static int ck_is_matching(const signed char *a){
  for (int x = 0; x < 14; x++){
    int y = a[x];
    if (y < 0 || y > 13 || y == x || a[y] != x) return 0;
  }
  return 1;
}

static unsigned long long ck_code(const signed char *a){   /* 4 bits per vertex */
  unsigned long long c = 0;
  for (int x = 0; x < 14; x++) c = c << 4 | (unsigned long long)a[x];
  return c;
}

static int ck_cmp(const void *p, const void *q){
  unsigned long long a = *(const unsigned long long *)p, b = *(const unsigned long long *)q;
  return (a > b) - (a < b);
}

/* the item of a block: the edges common to all 945 candidates, as two pairs (u<v) */
static int ck_item(int blk, int item[4]){
  int cnt[14][14];
  memset(cnt, 0, sizeof cnt);
  for (int j = 0; j < 945; j++){
    const signed char *a = PART[945 * blk + j];
    for (int x = 0; x < 14; x++) if (a[x] > x && a[x] < 14) cnt[x][(int)a[x]]++;
  }
  int n = 0;
  for (int x = 0; x < 14; x++) for (int y = x + 1; y < 14; y++)
    if (cnt[x][y] == 945){ if (n < 2){ item[2*n] = x; item[2*n+1] = y; } n++; }
  return n;
}

/* the same item written with the smaller edge first */
static void ck_sort_item(int it[4]){
  if (it[0] > it[1]){ int t = it[0]; it[0] = it[1]; it[1] = t; }
  if (it[2] > it[3]){ int t = it[2]; it[2] = it[3]; it[3] = t; }
  if (it[0] > it[2] || (it[0] == it[2] && it[1] > it[3])){
    int t0 = it[0], t1 = it[1]; it[0] = it[2]; it[1] = it[3]; it[2] = t0; it[3] = t1;
  }
}

static int ck_item_eq(const int a[4], const int b[4]){
  int x[4], y[4];
  memcpy(x, a, sizeof x); memcpy(y, b, sizeof y);
  ck_sort_item(x); ck_sort_item(y);
  return memcmp(x, y, sizeof x) == 0;
}

/* expected items of the blocks, in the order of the search program */
static int ck_expected_items(int nb, int items[][4]){
  int n = 0;
  for (int x = 3; x <= 13; x++){ int it[4] = {0, 1, 2, x}; memcpy(items[n++], it, sizeof it); }
  if (nb == 143){                          /* algorithm A: Lemma 3.1 */
    for (int a = 2; a <= 13; a++)
      for (int b = 2; b <= 13; b++) if (b != a){ int it[4] = {0, a, 1, b}; memcpy(items[n++], it, sizeof it); }
  } else {                                 /* algorithm B */
    int g1[10] = {4, 5, 6, 7, 8, 9, 10, 11, 0, 1};
    for (int t = 0; t < 10; t++){ int it[4] = {2, 3, g1[t], 13}; memcpy(items[n++], it, sizeof it); }
    int g2[10] = {5, 6, 7, 8, 9, 10, 12, 0, 1, 3};
    for (int t = 0; t < 10; t++){ int it[4] = {11, 13, 4, g2[t]}; memcpy(items[n++], it, sizeof it); }
    /* last stage: Lemma 3.1 with 0, 1, 2 replaced by 4, 5, C (any order) */
    for (int x = 0; x <= 13; x++) if (x != 4 && x != 5 && x != 12){ int it[4] = {4, 5, 12, x}; memcpy(items[n++], it, sizeof it); }
    for (int a = 0; a <= 13; a++) for (int b = 0; b <= 13; b++)
      if (a != 4 && a != 5 && b != 4 && b != 5 && a != b){ int it[4] = {4, a, 5, b}; memcpy(items[n++], it, sizeof it); }
  }
  return n;
}

void check_table(void *Cv, int nb){
  bitmask *C = (bitmask *)Cv;
  int ok_all = 1;
  long N = 945L * nb;
  const char *alg = (nb == 143) ? "A" : "B";
  out("\n===== independent check of the compatibility table (algorithm %s, %d blocks) =====\n", alg, nb);

  /* partitions of 7 and the forbidden relations */
  memset(ck_index, 255, sizeof ck_index);
  memset(ck_forbid, 0, sizeof ck_forbid);
  { int m[8] = {0}; ck_enum(7, 7, m); }
  static const char *code_name[16] = {"","","","","","","","",
    "(2,2,2,1)","(4,2,1)","(3,3,1)","(6,1)","(3,2,2)","(5,2)","(4,3)","(7)"};
  int nf = (int)(sizeof(forbid_list) / sizeof(forbid_list[0]));
  out("forbidden:");
  for (int t = 0; t < nf; t++){
    const char *s = code_name[forbid_list[t]];
    int found = 0;
    for (int q = 0; q < ck_nparts; q++) if (strcmp(ck_name[q], s) == 0){ ck_forbid[ck_key[q]] = 1; found = 1; }
    out(" %s", s);
    if (!found){ out(" (unknown)"); ok_all = 0; }
  }
  out("\n");

  /* 1. perfect matchings */
  long bad = 0;
  for (long u = 0; u < N; u++) if (!ck_is_matching(PART[u])) bad++;
  out("1. candidates that are not perfect matchings: %ld\n", bad);
  if (bad) ok_all = 0;

  /* 2. blocks */
  int (*items)[4] = malloc(sizeof(int[4]) * nb);
  int ne = ck_expected_items(nb, items);
  if (ne != nb){ out("unexpected number of blocks %d\n", ne); ok_all = 0; }
  long dup_in_block = 0, bad_item = 0;
  unsigned long long *codes = malloc(sizeof(unsigned long long) * 945);
  int *used_item = calloc(nb, sizeof(int));
  for (int blk = 0; blk < nb; blk++){
    for (int j = 0; j < 945; j++) codes[j] = ck_code(PART[945 * blk + j]);
    qsort(codes, 945, sizeof codes[0], ck_cmp);
    for (int j = 1; j < 945; j++) if (codes[j] == codes[j-1]) dup_in_block++;
    int it[4];
    int n = ck_item(blk, it);
    int good = (n == 2 && it[0] != it[2] && it[0] != it[3] && it[1] != it[2] && it[1] != it[3]);
    if (good){
      if (nb == 143 || blk < 31) good = ck_item_eq(it, items[blk]);
      else {                                /* algorithm B, last stage: any order, each item once */
        int f = -1;
        for (int q = 31; q < nb; q++) if (!used_item[q] && ck_item_eq(it, items[q])){ f = q; break; }
        if (f < 0) good = 0; else used_item[f] = 1;
      }
    }
    if (!good){ bad_item++; if (bad_item <= 5) out("   block %d: unexpected item\n", blk); }
  }
  out("2. repeated candidates within a block: %ld; blocks with an unexpected item: %ld\n", dup_in_block, bad_item);
  if (dup_in_block || bad_item) ok_all = 0;
  free(codes); free(used_item); free(items);
  if (nb == 143){
    unsigned long long *all = malloc(sizeof(unsigned long long) * N);
    for (long u = 0; u < N; u++) all[u] = ck_code(PART[u]);
    qsort(all, N, sizeof all[0], ck_cmp);
    long dup = 0;
    for (long u = 1; u < N; u++) if (all[u] == all[u-1]) dup++;
    out("   repeated candidates among all %ld: %ld (0 means that the blocks partition all perfect matchings)\n", N, dup);
    if (dup) ok_all = 0;
    free(all);
  }

  /* for testing the check itself only: CK_FLIP="u,k,l" changes one entry of C,
     and CK_ROWS=r checks only the first r rows */
  const char *flip = getenv("CK_FLIP");
  if (flip){
    long fu, fk, fl;
    if (sscanf(flip, "%ld,%ld,%ld", &fu, &fk, &fl) == 3 && fu >= 0 && fu < N && fk >= 0 && fk < nb && fl >= 0 && fl < 945){
      C[(size_t)fu * nb + fk].bits[fl >> 7] ^= (unsigned __int128)1 << (fl & 127);
      out("(test: one entry of C was changed: row %ld, block %ld, candidate %ld)\n", fu, fk, fl);
    }
  }
  long NR = N;
  const char *rows = getenv("CK_ROWS");
  if (rows){ long r = atol(rows); if (r > 0 && r < N) NR = r; out("(test: only the first %ld rows are checked)\n", NR); ok_all = 0; }

  /* 3. and 4. all entries of C */
  long long mism = 0, ones = 0, badrows = 0;
  int shown = 0;
  struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
  #pragma omp parallel for schedule(dynamic, 64) reduction(+:mism, ones, badrows)
  for (long u = 0; u < NR; u++){
    const signed char *a = PART[u];
    long hist[15];
    for (int q = 0; q < 15; q++) hist[q] = 0;
    for (int k = 0; k < nb; k++){
      const bitmask *row = &C[(size_t)u * nb + k];
      for (int l = 0; l < 945; l++){
        int sh;
        int key = ck_relation(a, PART[945 * k + l], &sh);
        int expect = (sh <= 1) && !ck_forbid[key];
        int bit = (int)(row->bits[l >> 7] >> (l & 127) & 1);
        ones += bit;
        if (bit != expect){
          mism++;
          #pragma omp critical
          { if (shown < 10){ out("   mismatch: candidate %ld of block %ld, candidate %d of block %d: table %d, expected %d\n",
                                u % 945, u / 945, l, k, bit, expect); shown++; } }
        }
        if (nb == 143) hist[ck_index[key]]++;
      }
    }
    if (nb == 143){
      int rowok = 1;
      for (int q = 0; q < ck_nparts; q++) if (hist[q] != ck_expected[q]) rowok = 0;
      if (!rowok) badrows++;
    }
  }
  clock_gettime(CLOCK_MONOTONIC, &t1);
  out("3. entries checked: %lld, entries equal to 1: %lld, mismatches: %lld (%.0f s)\n",
      (long long)NR * (long long)N, ones, mism, (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9);
  if (mism) ok_all = 0;
  if (nb == 143){
    out("4. candidates whose numbers of perfect matchings in each relation differ from 2^7 7!/z_{2mu}: %lld\n", badrows);
    out("   expected numbers:");
    for (int q = 0; q < ck_nparts; q++) out(" %s %ld", ck_name[q], ck_expected[q]);
    out("\n");
    if (badrows) ok_all = 0;
  }
  out("result: %s\n", ok_all ? "OK (the table agrees with the independent computation)" : "ERROR");
}
