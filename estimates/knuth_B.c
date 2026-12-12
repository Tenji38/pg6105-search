/* knuth_time_B_v1_20261126.c
 * Time-weighted Knuth estimator for algorithm B (search13_dyna2_forbid2.c), L_0 = #0, L_1 = #124.
 *  - probeBT() repeats search() node by node (same category choice, same per-candidate work:
 *    copy of used[] and masks[], update of covered categories, forward checking with early exit)
 *    and measures the work of each node with rdtsc.  Estimates: calls = 1 + sum prod d_i,
 *    time = sum (prod of d of the ancestors) * (ticks of the node).
 *  - At depth 11 (the 11 lines through 01 are placed) it counts h = number of (6,1) pairs among
 *    them and estimates the effect of isomorph rejection by S_12 on {2,...,D}: each class of
 *    pencils occurs 24h/|Aut| times among the depth-11 nodes (|Aut| = 1 assumed).
 *  - The compatibility matrix uses a fast relation code (SSSE3 pshufb: fixed points of p, p^2, p^3
 *    for p = m o n), checked against rel_code() on 2,000,000 random pairs at start-up.
 *  - FORBID_CODES=0 means nothing forbidden; several codes: -DFORBID_CODES="10,13".
 * Build: gcc -O3 -march=native -fopenmp -DFORBID_CODES=13 -o kbt_13 knuth_time_B_v1_20261126.c -lm
 * Run:   OMP_NUM_THREADS=2 TPROBE=180 ./kbt_13      (FULL=1 also runs the complete search)
 * The user-machine time is (estimated ticks / tsc frequency) * kappa, kappa = 0.576 calibrated
 * with the actual runs: B (7) 17,800 s, B (4,2,1) 199,643 s, A (4,2,1) 162,118 s.
 */
/*
 * search13_dyna2_forbid2.c  --  Search algorithm B for a partial geometry pg(6,10,5)
 *
 * Model
 *   The point graph of a pg(6,10,5) is the complement of the triangular graph T(14).
 *   Points  = the 91 edges (2-subsets) of K_14 on the vertex set {0,1,...,9,A,B,C,D}
 *             (vertices are written in hexadecimal: A=10, ..., D=13).
 *   Lines   = 143 perfect matchings (1-factors) of K_14, each containing 7 points.
 *   A set of 143 perfect matchings is the line set of a pg(6,10,5) if and only if
 *   every two disjoint edges of K_14 lie in exactly one chosen matching; equivalently,
 *   any two chosen matchings share at most one edge (since 143 * 21 = 3003).
 *
 * Relation between two lines
 *   The union of two perfect matchings is a disjoint union of even cycles
 *   (a shared edge counts as a cycle of length 2).  Halving the cycle lengths gives
 *   a partition of 7, called the relation (type) of the two lines.  If the two lines
 *   share at most one edge, the relation is one of the following eight types,
 *   encoded by 4-bit codes:
 *     1000 = 8 : (2,2,2,1)    1001 = 9 : (4,2,1)    1010 = 10: (3,3,1)   1011 = 11: (6,1)
 *     1100 = 12: (3,2,2)      1101 = 13: (5,2)      1110 = 14: (4,3)     1111 = 15: (7)
 *   Codes 8-11 (one shared edge) are for intersecting lines, 12-15 for disjoint lines.
 *
 * Forbidden relations
 *   FORBID_CODES lists the relation codes that are not allowed between any two lines
 *   (one or more codes, separated by commas).  If the search finds no solution,
 *   every pg(6,10,5) must contain two lines in one of the forbidden relations.
 *     Example: #define FORBID_CODES 15      forbids (7) only
 *              #define FORBID_CODES 15, 9   forbids (7) and (4,2,1)
 *     At compile time: gcc -O3 -march=native -DFORBID_CODES="15,9" search13_dyna2_forbid2.c
 *
 * Fixed lines (without loss of generality)
 *   L_0 = {01,23,45,67,89,AB,CD} (candidate #0 of category #0).
 *   Algorithm B assumes that the second line L_1 is a candidate of category #1 that
 *   contains the edge BD (categories #21-#30 search the lines through BD other than
 *   L_1 and the line of category #18).  L_1 is chosen as follows:
 *     code 11 = (6,1) not forbidden             -> L_1 = #124 ((6,1) with L_0)
 *     11 forbidden, 10 = (3,3,1) not forbidden  -> L_1 = #109 ((3,3,1) with L_0)
 *     both 11 and 10 forbidden                  -> error
 *   This is justified because every pg(6,10,5) contains two lines in relation (6,1)
 *   (shown by a separate exhaustive search), and every line is in relation (6,1) or
 *   (3,3,1) with at least 28 other lines, so a (3,3,1) pair exists if no (6,1) pair does.
 *
 * Search order (categories, "slots")
 *   #0  - #10  : lines through 01 and 2x            (x = 3,...,D)
 *   #11 - #20  : lines through 23 and xD            (x = 4,...,B,0,1)
 *   #21 - #30  : lines through BD and 4x            (x = 5,...,A,C,0,1,3)
 *   #31 - #173 : lines through 45 and xC  (#31-#41), and lines through 4y and 5x (#42-#173);
 *                these 143 categories partition all lines, and a category is marked
 *                as covered when an earlier line already lies in it.
 *   Categories #0-#30 are searched in a fixed order; from line 31 on, the next category
 *   is chosen dynamically by the minimum-remaining-values (MRV) rule.
 *   Forward checking: after a line is placed, the candidate set of every unfilled
 *   category is intersected with the compatibility matrix C; the branch is cut as soon
 *   as some candidate set becomes empty.
 *
 * Output
 *   Everything printed to the screen is also appended to LOG_FILE.
 *   Pressing Ctrl+C asks for confirmation before exiting; the timer is paused meanwhile.
 *
 * Compile (GCC 14 or later is required for __builtin_popcountg):
 *   gcc -O3 -march=native -o search13_dyna2_forbid2 search13_dyna2_forbid2.c
 *   The compatibility matrix C needs about 3.7 GB of memory.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <stdarg.h>
#include <signal.h>
#include <errno.h>
#include <math.h>
#include <omp.h>
#include <immintrin.h>
#include <x86intrin.h>

#ifndef FORBID_CODES
#ifdef FORBID_CODE                       /* compatibility with the older single-code option */
#define FORBID_CODES FORBID_CODE
#else
#define FORBID_CODES 9                   /* default: forbid (4,2,1) */
#endif
#endif

/* ===== Print to both the screen and the log file ===== */
#define LOG_FILE "knuthB_log.txt"
static FILE *logfp = NULL;
static void out(const char *fmt, ...){
    va_list ap;
    va_start(ap, fmt); vprintf(fmt, ap); va_end(ap);
    if (logfp){ va_start(ap, fmt); vfprintf(logfp, fmt, ap); va_end(ap); }
}
static const int forbid_list[] = { FORBID_CODES };
static int FMASK = 0;                    /* bit c is set <=> relation code c is forbidden */
static int START_DEPTH = 2;              /* depth at which the search starts (always 2 here) */
static int L1_CAND = 124;                /* candidate of category #1 fixed as the second line L_1 */
static int L1_CODE = 11;                 /* relation between L_0 and L_1 (for checking) */

/* Build FMASK from forbid_list and print the settings */
static void setup_forbid(void){
    static const char *name[16]={"","","","","","","","",
      "(2,2,2,1)","(4,2,1)","(3,3,1)","(6,1)","(3,2,2)","(5,2)","(4,3)","(7)"};
    int n = sizeof(forbid_list)/sizeof(forbid_list[0]);
    out("forbidden relations:");
    for (int t=0;t<n;t++){
      int c = forbid_list[t];
      if (c==0) continue;
      if (c<8 || c>15){ out("\nFORBID_CODES must be between 8 and 15 (got %d)\n", c); exit(1); }
      FMASK |= 1<<c;
      out(" %d=%s", c, name[c]);
    }
    out("\n");
    if ((FMASK>>11 & 1) && (FMASK>>10 & 1)) {
      out("Error: codes 11 = (6,1) and 10 = (3,3,1) cannot both be forbidden.\n"
             "(Algorithm B fixes L_1 as a (6,1) or (3,3,1) partner of L_0. Every line is in\n"
             " relation (6,1) or (3,3,1) with at least 28 other lines, so no pg exists\n"
             " if both relations are forbidden.)\n");
      exit(1);
    }
    if (FMASK>>11 & 1) { L1_CAND = 109; L1_CODE = 10; }   /* (6,1) forbidden -> fix a (3,3,1) partner */
    out("L_1 = #%d (relation code %d with L_0)\n", L1_CAND, L1_CODE);
}

typedef unsigned __int128 line;
typedef unsigned char byte;

typedef struct {
    unsigned __int128 bits[8];
} bitmask;

typedef struct {
    int p1, p2;
    int q1, q2;
} CategoryPairs;

static CategoryPairs cat_pairs[174];
static char raw_lines[174 * 945 * 14];
static long mrv_31_count = 0;
static int timeup=0; static double tend=1e300;
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static bitmask *gC;


/* ===== Partner array of each line (PART[line][x] = partner of vertex x) and relation codes ===== */
static signed char PART[174*945][14];

/* Return the 4-bit relation code of two lines from the cycle type of their union
   (returns 0 if they share two or more edges) */
static inline int rel_code(const signed char *a, const signed char *b){
    int seen=0, comps=0, shared=0, maxlen=0;
    for (int s=0;s<14;s++){
        if (seen>>s&1) continue;
        int x=s, n=0;
        do { seen|=1<<x; int y=a[x]; seen|=1<<y; n++; x=b[y]; } while (x!=s);
        comps++; if (n==1) shared++; if (n>maxlen) maxlen=n;
    }
    if (shared>=2) return 0;
    if (shared==1){ if (comps==2) return 11; if (comps==4) return 8; if (maxlen==4) return 9; return 10; }
    if (comps==1) return 15; if (comps==3) return 12; if (maxlen==5) return 13; return 14;
}

/* ===== Progress estimate (which candidate is being tried at each depth) ===== */
static double nd_[143], rk_[143];
static struct timespec t_start;
static double paused_total = 0;         /* total time (s) spent in the Ctrl+C confirmation */
static int timer_started = 0;           /* whether the search timer has started */
static double diff_sec(struct timespec a, struct timespec b){
    return (b.tv_sec-a.tv_sec)+(b.tv_nsec-a.tv_nsec)*1e-9; }
static double elapsed(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return diff_sec(t_start,t) - paused_total; }   /* excludes paused time */

/* ===== Ask for confirmation when Ctrl+C is pressed ===== */
static volatile sig_atomic_t sigint_flag = 0;
static long *g_count = NULL;            /* used for the final report */
static unsigned char *g_rec = NULL;
static void on_sigint(int sig){ (void)sig; sigint_flag = 1; }
static void confirm_exit(void){
    struct timespec p0, p1; clock_gettime(CLOCK_MONOTONIC,&p0);   /* the timer is paused from here */
    char buf[64]; int yes = 0;
    fprintf(stderr, "\nCtrl+C pressed. Quit the search? [y/N]: "); fflush(stderr);
    sigint_flag = 0;
    for (;;) {
        if (fgets(buf, sizeof buf, stdin) == NULL) {
            if (errno == EINTR) { clearerr(stdin); errno = 0; continue; }
            fprintf(stderr, "(cannot read input; continuing the search)\n"); buf[0] = 0; break;
        }
        break;
    }
    yes = (buf[0]=='y' || buf[0]=='Y');
    clock_gettime(CLOCK_MONOTONIC,&p1);
    double dt = diff_sec(p0,p1);
    if (yes) {
        out("Stopped by Ctrl+C: count %ld, rec %d, time %.0f s\n",
            g_count ? *g_count : 0L, g_rec ? (int)*g_rec : 0, timer_started ? elapsed() - dt : 0.0);
        if (logfp) fclose(logfp);
        exit(130);
    }
    if (timer_started) paused_total += dt;          /* exclude the paused time from the timer */
    out("(Paused for %.0f s by Ctrl+C, then resumed; this time is excluded from 'time')\n", dt);
    sigint_flag = 0;
}

static double progress(int depth){ /* estimated fraction of the search tree already finished
                                   (assumes subtrees of equal size at each depth) */
    double f=0, w=1;
    for (int d=START_DEPTH; d<=depth; d++){ if (nd_[d]<=0) break; f += w*rk_[d]/nd_[d]; w /= nd_[d]; }
    return f;
}

void swap (char *a, char *b){
    char c = *a;
    *a = *b;
    *b = c;
}

void makemat (char a[], char L[]){
    int i,j,k,l,m;
    int count=0;

    for (i=0;i<9;i++){
        for (j=0;j<7;j++){
            for (k=0;k<5;k++){
                for (l=0;l<3;l++){
                    for (m=0;m<14;m++){
                        L[count*14+m]=a[m];
                    }
                    count++;
                    if(l<2){
                        swap(&a[11],&a[12+l]);
                    }else{
                        for (m=1;m>=0;m--){
                            swap(&a[11],&a[12+m]);
                        }
                    }
                }
                if(k<4){
                    swap(&a[9],&a[10+k]);
                }else{
                    for (m=3;m>=0;m--){
                        swap(&a[9],&a[10+m]);
                    }
                }
            }
            if(j<6){
                swap(&a[7],&a[8+j]);
            }else{
                for (m=5;m>=0;m--){
                    swap(&a[7],&a[8+m]);
                }
            }
        }
        if(i<8){
            swap(&a[5],&a[6+i]);
        }else{
            for (m=7;m>=0;m--){
                swap(&a[5],&a[6+m]);
            }
        }
    }
}

// Index (0-90) of the edge {u, v}

inline int get_edge_index(int u, int v) {
    if (u > v) {
        int t = u; u = v; v = t;
    }
    return 12 * u - u * (u - 1) / 2 + v - 1;
}

inline void mask_and(bitmask *dest, const bitmask *allowed) {
    for (int k = 0; k < 8; k++) {
        dest->bits[k] &= allowed->bits[k];
    }
}

inline int is_empty(const bitmask *mask) {
    for (int k = 0; k < 8; k++) {
        if (mask->bits[k] != 0) return 0;
    }
    return 1;
}

inline int bitmask_popcount(const bitmask *mask) {
    int count = 0;
    for (int k = 0; k < 8; k++) {
        uint64_t low = (uint64_t)(mask->bits[k]);
        uint64_t high = (uint64_t)(mask->bits[k] >> 64);
        count += __builtin_popcountll(low) + __builtin_popcountll(high);
    }
    return count;
}

// Partner of vertex 4 in a line
int get_partner_of_4(const char line_14[14]) {
    for (int k = 0; k < 7; k++) {
        int u = line_14[2 * k];
        int v = line_14[2 * k + 1];
        if (u == 4) return v;
        if (v == 4) return u;
    }
    return -1;
}

// Category "BD 4X" (#21-#30) to exclude, where X is the partner of 4 in the line of category #18
int get_g2_exclude_cat(int partner_4) {
    switch (partner_4) {
        case 5:  return 21; // BD 45
        case 6:  return 22; // BD 46
        case 7:  return 23; // BD 47
        case 8:  return 24; // BD 48
        case 9:  return 25; // BD 49
        case 10: return 26; // BD 4A
        case 12: return 27; // BD 4C
        case 0:  return 28; // BD 04
        case 1:  return 29; // BD 14
        case 3:  return 30; // BD 34
        default: return -1;
    }
}

// Whether a line contains the edge {u, v}
inline int line_has_pair(const char line_14[14], int u, int v) {
    for (int k = 0; k < 7; k++) {
        int x = line_14[2 * k];
        int y = line_14[2 * k + 1];
        if ((x == u && y == v) || (x == v && y == u)) return 1;
    }
    return 0;
}

// Mark the categories #31-#173 that are covered by a newly chosen line

/* ===== fast relation code with SSSE3 (p = m o n; fixed points of p, p^2, p^3) ===== */
static __m128i *PV = NULL;
static inline int relcode_fast(__m128i m, __m128i n){
  const __m128i id = _mm_setr_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
  __m128i p  = _mm_shuffle_epi8(m, n);
  __m128i p2 = _mm_shuffle_epi8(p, p);
  __m128i p3 = _mm_shuffle_epi8(p2, p);
  int f1 = __builtin_popcount(_mm_movemask_epi8(_mm_cmpeq_epi8(p , id))) - 2;
  int f2 = __builtin_popcount(_mm_movemask_epi8(_mm_cmpeq_epi8(p2, id))) - 2;
  int f3 = __builtin_popcount(_mm_movemask_epi8(_mm_cmpeq_epi8(p3, id))) - 2;
  int c1 = f1>>1; if (c1>=2) return 0;
  int c2 = (f2-f1)>>2, c3 = (f3-f1)/6;
  if (c1==1){ if (c2==3) return 8; if (c2==1) return 9; if (c3==2) return 10; return 11; }
  if (c3==1 && c2==2) return 12; if (c2==1) return 13; if (c3==1) return 14; return 15;
}

void update_covered_categories(const char line_14[14], byte used[174]) {
    for (int c = 31; c < 174; c++) {
        if (used[c]) continue;
        int p1 = cat_pairs[c].p1, p2 = cat_pairs[c].p2;
        int q1 = cat_pairs[c].q1, q2 = cat_pairs[c].q2;

        if (line_has_pair(line_14, p1, p2) && line_has_pair(line_14, q1, q2)) {
            used[c] = 1;
        }
    }
}

// Print the current state:
//   e[0..20], then "X |" (X = partner of 4 in the line of category #18), e[21..29],
//   then "category-31, candidate, |" for each line from line 31 on
void print_status(long count, byte depth, byte rec, short e[], byte cat_choice[], char chosen_lines[143][14]) {
    out("count: %ld (depth: %d rec: %d) ", count, depth, rec);

    for (int j = 0; j <= depth; j++) {
        if (j <= 20) { // lines 1-21
            out("%3d, ", e[j]);
            if (j == 20) {
                int partner_4 = get_partner_of_4(chosen_lines[18]);
                out("\n%2d | ", partner_4);
            }
        } else if (j <= 29) { // lines 22-30
            out("%3d, ", e[j]);
            if (j == 29) {
                out("\n");
            }
        } else { // line 31 onward
            int cat_id = (int)cat_choice[j] - 31;
            out("%3d, %3d, |", cat_id, e[j]);
        }
    }
    out("\n  time %.0f s, progress %.3e\n", elapsed(), progress(depth));
}

// Whether category c may be chosen for line 31.
//   After the first 30 lines (the pencils of the points 01, 23 and BD) are placed, a point
//   4y with y in {6,7,8,9,A,C} \ {X} lies on exactly three placed lines (one from each
//   pencil), so 8 of its 11 lines remain.  Line 31 is chosen (by MRV) among the categories
//   {4y, 5x} with such a y; the points 04, 14, 24, 34, 45, 4B, 4D and 4X are excluded,
//   where X is the partner of 4 in the line of category #18 (through 23 and BD).
//   X is never 5: the line of category #18 contains 23, and a line containing both 23 and
//   45 would share two points with L_0.  If X is 0 or 1, it is already in the excluded
//   list, so there are 6 values of y (66 categories); otherwise there are 5 values
//   (55 categories).
//   Lines 32-38 then fill the remaining 7 categories through the same point 4y (MRV).
//   Every category #31-#173 contains an edge through 4 (45 in pattern A, 4y in pattern B)
//   and its other edge is the "5*" edge, so the first test below always decides the result;
//   the second test ("5*") is never reached and is kept only for clarity.
int is_valid_case2_cat31(int c, int partner_4) {
    int p1 = cat_pairs[c].p1;
    int p2 = cat_pairs[c].p2;
    int q1 = cat_pairs[c].q1;
    int q2 = cat_pairs[c].q2;

    // first edge through 4 ("4*")
    if (p1 == 4 || p2 == 4) {
        int other_4 = (p1 == 4) ? p2 : p1;
        // exclude 04, 14, 24, 34, 45, 4B, 4D and 4X (X = partner of 4 in the line of category #18)
        if (other_4 == 0 || other_4 == 1 || other_4 == 2 || other_4 == 3 ||
            other_4 == 5 || other_4 == 11 || other_4 == 13 || other_4 == partner_4) {
            return 0;
        }
        return 1;
    }

    // second edge through 5 ("5*")
    if (q1 == 5 || q2 == 5) {
        return 1;
    }

    return 0;
}

// Choose the next category dynamically (MRV)
int select_next_category(const bitmask masks[], const byte used[], byte depth, byte cat_choice[], int partner_4) {
    int best_c = -1;
    int min_val = 9999;

    if (depth == 30) { // line 31
        for (int c = 31; c < 174; c++) {
            if (used[c]) continue;
            if (!is_valid_case2_cat31(c, partner_4)) continue;
            int cnt = bitmask_popcount(&masks[c]);
            if (cnt < min_val) {
                min_val = cnt;
                best_c = c;
            }
        }
        if (best_c == -1) { // fallback
            for (int c = 31; c < 174; c++) {
                if (used[c]) continue;
                int cnt = bitmask_popcount(&masks[c]);
                if (cnt < min_val) {
                    min_val = cnt;
                    best_c = c;
                }
            }
        }
    } else if (depth >= 31 && depth <= 37) { // lines 32-38: MRV among the remaining categories through the same point 4y as line 31
        int base_cat = cat_choice[30];
        int base_p2 = cat_pairs[base_cat].p2;
        for (int c = 31; c < 174; c++) {
            if (used[c]) continue;
            if (cat_pairs[c].p1 == cat_pairs[base_cat].p1 && cat_pairs[c].p2 == base_p2) {
                int cnt = bitmask_popcount(&masks[c]);
                if (cnt < min_val) {
                    min_val = cnt;
                    best_c = c;
                }
            }
        }
        if (best_c == -1) {
            for (int c = 31; c < 174; c++) {
                if (used[c]) continue;
                int cnt = bitmask_popcount(&masks[c]);
                if (cnt < min_val) {
                    min_val = cnt;
                    best_c = c;
                }
            }
        }
    } else { // line 39 onward: global MRV
        for (int c = 31; c < 174; c++) {
            if (used[c]) continue;
            int cnt = bitmask_popcount(&masks[c]);
            if (cnt < min_val) {
                min_val = cnt;
                best_c = c;
            }
        }
    }

    return best_c;
}


/* ===== Knuth probe replicating the category choice and forward checking of search() ===== */
static bitmask P_masks0[174]; static byte P_used0[174]; static char P_lines0[143][14]; static byte P_cat0[143];
static inline uint64_t xs64(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; return *s=x; }
static double probeB(uint64_t *rs, int *leaf){
    bitmask masks[174]; byte used[174]; char lines[143][14]; byte cat_choice[143];
    memcpy(masks,P_masks0,sizeof masks); memcpy(used,P_used0,174); memcpy(lines,P_lines0,sizeof lines); memcpy(cat_choice,P_cat0,143);
    int depth=2; double est=1, prod=1;
    for(;;){
        int c=-1;
        if (depth<=20) c=depth;
        else if (depth<=29) { for(int i=21;i<=30;i++) if(!used[i]){c=i;break;} }
        else { int p4=get_partner_of_4(lines[18]); c=select_next_category(masks,used,(byte)depth,cat_choice,p4); }
        cat_choice[depth]=(byte)c;
        int d=0, chosen=-1;
        int check_start = (depth <= 20) ? (depth + 1) : ((depth <= 29) ? 21 : 31);
        for (short i=0;i<945;i++){
            if (!((masks[c].bits[i/128] >> (i%128)) & 1)) continue;
            const char *ln=&raw_lines[(c*945+i)*14];
            byte nu[174]; memcpy(nu,used,174); nu[c]=1; update_covered_categories(ln,nu);
            if (c==18){ int ex=get_g2_exclude_cat(get_partner_of_4(ln)); if(ex!=-1) nu[ex]=1; }
            int ok=1;
            for (int j=check_start;j<174;j++){ if(nu[j]) continue; const bitmask *row=&gC[(945*c+i)*174+j]; int nz=0;
                for(int q=0;q<8;q++) nz |= (masks[j].bits[q]&row->bits[q])!=0; if(!nz){ok=0;break;} }
            if(ok){ d++; if(xs64(rs)%d==0) chosen=i; }
        }
        if (d==0){ *leaf=depth; return est; }
        prod*=d; est+=prod;
        const char *ln=&raw_lines[(c*945+chosen)*14];
        memcpy(lines[depth],ln,14);
        byte nu[174]; memcpy(nu,used,174); nu[c]=1; update_covered_categories(ln,nu);
        if (c==18){ int ex=get_g2_exclude_cat(get_partner_of_4(ln)); if(ex!=-1) nu[ex]=1; }
        for (int j=check_start;j<174;j++){ if(nu[j]) continue; mask_and(&masks[j],&gC[(945*c+chosen)*174+j]); }
        memcpy(used,nu,174);
        depth++;
        if (depth==143){ *leaf=143; return est; }
    }
}


/* ===== Time-weighted Knuth probe: replicates search() node by node (same work per node) ===== */
typedef struct { double calls, ticks, calls_rej, ticks_rej, p11, cls11, h11w; int leaf; } probe_res;
static probe_res probeBT(uint64_t *rs){
    probe_res R; memset(&R,0,sizeof R);
    bitmask masks[174]; byte used[174]; char lines[143][14]; byte cat_choice[143]; short ecand[143]; byte ecat[143];
    memcpy(masks,P_masks0,sizeof masks); memcpy(used,P_used0,174); memcpy(lines,P_lines0,sizeof lines); memcpy(cat_choice,P_cat0,143);
    ecat[0]=0; ecand[0]=0; ecat[1]=1; ecand[1]=L1_CAND;
    int depth=2; double prod=1, rejw=1.0; R.calls=1; R.calls_rej=1;
    for(;;){
        uint64_t t0=__rdtsc();
        int c=-1;
        if (depth<=20) c=depth;
        else if (depth<=29) { for(int i=21;i<=30;i++) if(!used[i]){c=i;break;} }
        else { int p4=get_partner_of_4(lines[18]); c=select_next_category(masks,used,(byte)depth,cat_choice,p4); }
        cat_choice[depth]=(byte)c;
        volatile int ndv = bitmask_popcount(&masks[c]); (void)ndv;
        int d=0, chosen=-1;
        int check_start = (depth <= 20) ? (depth + 1) : ((depth <= 29) ? 21 : 31);
        for (short i=0;i<945;i++){
            if (!((masks[c].bits[i/128] >> (i%128)) & 1)) continue;
            const char *ln=&raw_lines[(c*945+i)*14];
            byte next_used[174]; memcpy(next_used,used,174); next_used[c]=1; update_covered_categories(ln,next_used);
            if (c==18){ int ex=get_g2_exclude_cat(get_partner_of_4(ln)); if(ex!=-1) next_used[ex]=1; }
            bitmask next_masks[174]; memcpy(next_masks, masks, sizeof(bitmask)*174);
            int p=1;
            for (int j=check_start;j<174;j++){ if(next_used[j]) continue; mask_and(&next_masks[j],&gC[(945*c+i)*174+j]); if(is_empty(&next_masks[j])){p=0;break;} }
            if(p){ d++; if(xs64(rs)%d==0) chosen=i; }
        }
        double dt=(double)(__rdtsc()-t0);
        R.ticks += prod*dt; R.ticks_rej += prod*rejw*dt;
        if (d==0){ R.leaf=depth; return R; }
        const char *ln=&raw_lines[(c*945+chosen)*14];
        memcpy(lines[depth],ln,14); ecat[depth]=(byte)c; ecand[depth]=chosen;
        byte nu[174]; memcpy(nu,used,174); nu[c]=1; update_covered_categories(ln,nu);
        if (c==18){ int ex=get_g2_exclude_cat(get_partner_of_4(ln)); if(ex!=-1) nu[ex]=1; }
        for (int j=check_start;j<174;j++){ if(nu[j]) continue; mask_and(&masks[j],&gC[(945*c+chosen)*174+j]); }
        memcpy(used,nu,174);
        prod*=d; R.calls+=prod; R.calls_rej+=prod*rejw;
        depth++;
        if (depth==11){
            int h=0;
            for(int a=0;a<11;a++) for(int b=a+1;b<11;b++)
                if (rel_code(PART[945*ecat[a]+ecand[a]], PART[945*ecat[b]+ecand[b]])==11) h++;
            rejw = 1.0/(24.0*h);
            R.p11=prod; R.cls11=prod*rejw; R.h11w=prod*h;
            R.calls_rej += prod*rejw - prod;   /* the depth-11 nodes themselves are also reduced */
        }
        if (depth==143){ R.leaf=143; return R; }
    }
}

void search(short e[], byte cat_choice[], bitmask masks[], bitmask C[], byte depth,
            byte *rec, long *count, byte used[], char chosen_lines[143][14]) {

    if (timeup) return;
    (*count)++;
    if (((*count)&1023)==0 && now_s()>tend) { timeup=1; return; }
    if (sigint_flag) confirm_exit();    /* ask for confirmation if Ctrl+C was pressed */

    int c = -1;
    if (depth <= 20) {
        c = depth; // categories #0-#20 in a fixed order
    } else if (depth <= 29) {
        for (int i = 21; i <= 30; i++) {
            if (!used[i]) {
                c = i;
                break;
            }
        }
    } else { // depth >= 30
        int partner_4 = get_partner_of_4(chosen_lines[18]);
        c = select_next_category(masks, used, depth, cat_choice, partner_4);

        if (depth == 30) {
            mrv_31_count++;
            if (0) {
                int opts = bitmask_popcount(&masks[c]);
                out("31-select count: %ld, line_id: %d, candidates: %d\n", mrv_31_count, c - 31, opts);
            }
        }
    }

    cat_choice[depth] = (byte)c;
    bitmask current = masks[c];
    nd_[depth] = bitmask_popcount(&current); rk_[depth] = 0;   /* record progress */
    int r = 0;                                                  /* rank of the current candidate */

    for (short i = 0; i < 945; i++) {
        if (!((current.bits[i/128] >> (i%128)) & 1)) continue;
        rk_[depth] = r++;

        e[depth] = i;
        memcpy(chosen_lines[depth], &raw_lines[(c * 945 + i) * 14], 14);

        byte next_used[174];
        memcpy(next_used, used, 174);
        next_used[c] = 1;

        // mark categories #31-#173 covered by the new line
        update_covered_categories(chosen_lines[depth], next_used);

        // after the line of category #18 (through 23 and BD; the 19th line): exclude category "BD 4X", already covered by it
        if (c == 18) {
            int partner_4 = get_partner_of_4(chosen_lines[depth]);
            int ex_cat = get_g2_exclude_cat(partner_4);
            if (ex_cat != -1) next_used[ex_cat] = 1;
        }

        bitmask next_masks[174];
        memcpy(next_masks, masks, sizeof(bitmask) * 174);

        byte p = 1;

        // forward checking
        int check_start = (depth <= 20) ? (depth + 1) : ((depth <= 29) ? 21 : 31);
        for (int j = check_start; j < 174; j++) {
            if (next_used[j]) continue;
            mask_and(&next_masks[j], &C[(945 * c + i) * 174 + j]);
            if (is_empty(&next_masks[j])) {
                p = 0;
                break;
            }
        }

        if (p) {
            if (depth + 1 > *rec) {
                *rec = depth + 1;
                out("new record! ");
                print_status(*count, depth, *rec, e, cat_choice, chosen_lines);
            }
            if (depth == 142) {
                out("solution ");
                print_status(*count, depth, *rec, e, cat_choice, chosen_lines);
                return;
            }
            search(e, cat_choice, next_masks, C, depth + 1, rec, count, next_used, chosen_lines);
        }
    }
}

int main(void){
    setvbuf(stdout, NULL, _IOLBF, 0);   /* line-buffered even when redirected to a file */

    /* open the log file (append; earlier runs are kept) */
    logfp = fopen(LOG_FILE, "a");
    if (logfp == NULL) { perror(LOG_FILE); exit(1); }
    setvbuf(logfp, NULL, _IOLBF, 0);    /* line-buffered */
    { time_t now = time(NULL); char ts[64];
      strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", localtime(&now));
      out("===== start %s =====\n", ts); }

    /* Ctrl+C asks for confirmation instead of quitting immediately */
    { struct sigaction sa; memset(&sa, 0, sizeof sa);
      sa.sa_handler = on_sigint; sigemptyset(&sa.sa_mask); sa.sa_flags = SA_RESTART;
      sigaction(SIGINT, &sa, NULL); }

    setup_forbid();                      /* set up the forbidden relations */

    char tmp[14*945];
    char a[14];
    char flag[12];
    char flag_all[14];

    int i,j,k,l,m,n;

    line L[945*174];

    byte rec = 1;
    long count = 0;
    g_count = &count; g_rec = &rec;      /* used when stopped by Ctrl+C */

    short e[143];
    byte cat_choice[143];
    byte used[174];
    char chosen_lines[143][14];

    bitmask masks[174];

    memset(masks, 0, sizeof(bitmask) * 174);
    memset(used, 0, 174);

    for (i = 0; i < 174; i++) {
        for (j = 0; j < 945; j++) {
            masks[i].bits[j/128] |= ((unsigned __int128)1 << (j%128));
        }
    }

    for (i = 0; i < 945 * 174; i++) {
        L[i] = 0;
    }

    // --- Group 0: categories #0-#10 (11): lines through 01 and 23, ..., 01 and 2D ---
    for (i = 0; i < 11; i++) {
        for (k = 0; k < 12; k++) flag[k] = 1;
        n = 0;
        a[0] = 0; a[1] = 1;
        a[2] = 2; a[3] = 3 + i;
        flag[0] = 0; flag[1 + i] = 0;
        for (k = 0; k < 12; k++) {
            if (flag[k] == 1) {
                a[4 + n] = k + 2;
                n++;
            }
        }
        cat_pairs[i].p1 = 0; cat_pairs[i].p2 = 1;
        cat_pairs[i].q1 = 2; cat_pairs[i].q2 = 3 + i;

        makemat(a, tmp);
        for (k = 0; k < 945; k++) {
            memcpy(&raw_lines[(i * 945 + k) * 14], &tmp[14 * k], 14);
            for (l = 0; l < 7; l++) {
                m = get_edge_index(tmp[14*k + 2*l], tmp[14*k + 2*l + 1]);
                L[945 * i + k] |= ((unsigned __int128)1 << m);
            }
        }
    }

    // --- Group 1: categories #11-#20 (10): lines through 23 and 4D, 5D, ..., 1D ---
    int g1_pairs[10][2] = {
        {4, 13}, {5, 13}, {6, 13}, {7, 13}, {8, 13},
        {9, 13}, {10, 13}, {11, 13}, {0, 13}, {1, 13}
    };
    for (i = 0; i < 10; i++) {
        int cat_idx = 11 + i;
        int p3 = g1_pairs[i][0];
        int p4 = g1_pairs[i][1];

        for (k = 0; k < 14; k++) flag_all[k] = 1;
        flag_all[2] = 0; flag_all[3] = 0;
        flag_all[p3] = 0; flag_all[p4] = 0;

        a[0] = 2; a[1] = 3;
        a[2] = (p3 < p4) ? p3 : p4;
        a[3] = (p3 < p4) ? p4 : p3;

        n = 0;
        for (k = 0; k < 14; k++) {
            if (flag_all[k]) {
                a[4 + n] = k;
                n++;
            }
        }

        cat_pairs[cat_idx].p1 = 2; cat_pairs[cat_idx].p2 = 3;
        cat_pairs[cat_idx].q1 = a[2]; cat_pairs[cat_idx].q2 = a[3];

        makemat(a, tmp);
        for (k = 0; k < 945; k++) {
            memcpy(&raw_lines[(cat_idx * 945 + k) * 14], &tmp[14 * k], 14);
            for (l = 0; l < 7; l++) {
                m = get_edge_index(tmp[14*k + 2*l], tmp[14*k + 2*l + 1]);
                L[945 * cat_idx + k] |= ((unsigned __int128)1 << m);
            }
        }
    }

    // --- Group 2: categories #21-#30 (10): lines through BD and 45, 46, ..., 34 ---
    int g2_pairs[10][2] = {
        {4, 5}, {4, 6}, {4, 7}, {4, 8}, {4, 9},
        {4, 10}, {4, 12}, {0, 4}, {1, 4}, {3, 4}
    };
    for (i = 0; i < 10; i++) {
        int cat_idx = 21 + i;
        int p3 = g2_pairs[i][0];
        int p4 = g2_pairs[i][1];

        for (k = 0; k < 14; k++) flag_all[k] = 1;
        flag_all[11] = 0; flag_all[13] = 0; // B, D
        flag_all[p3] = 0; flag_all[p4] = 0;

        a[0] = 11; a[1] = 13;
        a[2] = (p3 < p4) ? p3 : p4;
        a[3] = (p3 < p4) ? p4 : p3;

        n = 0;
        for (k = 0; k < 14; k++) {
            if (flag_all[k]) {
                a[4 + n] = k;
                n++;
            }
        }

        cat_pairs[cat_idx].p1 = 11; cat_pairs[cat_idx].p2 = 13;
        cat_pairs[cat_idx].q1 = a[2]; cat_pairs[cat_idx].q2 = a[3];

        makemat(a, tmp);
        for (k = 0; k < 945; k++) {
            memcpy(&raw_lines[(cat_idx * 945 + k) * 14], &tmp[14 * k], 14);
            for (l = 0; l < 7; l++) {
                m = get_edge_index(tmp[14*k + 2*l], tmp[14*k + 2*l + 1]);
                L[945 * cat_idx + k] |= ((unsigned __int128)1 << m);
            }
        }
    }

    // --- Group 3: categories #31-#173 (143) ---
    // Pattern A (#31-#41): lines through 45 and 0C, ..., CD (11)
    int b0_X[11] = {0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 13};
    for (i = 0; i < 11; i++) {
        int cat_idx = 31 + i;
        int p3 = b0_X[i];
        int p4 = 12; // C

        for (k = 0; k < 14; k++) flag_all[k] = 1;
        flag_all[4] = 0; flag_all[5] = 0;
        flag_all[p3] = 0; flag_all[p4] = 0;

        a[0] = 4; a[1] = 5;
        a[2] = (p3 < p4) ? p3 : p4;
        a[3] = (p3 < p4) ? p4 : p3;

        n = 0;
        for (k = 0; k < 14; k++) {
            if (flag_all[k]) {
                a[4 + n] = k;
                n++;
            }
        }

        cat_pairs[cat_idx].p1 = 4; cat_pairs[cat_idx].p2 = 5;
        cat_pairs[cat_idx].q1 = a[2]; cat_pairs[cat_idx].q2 = a[3];

        makemat(a, tmp);
        for (k = 0; k < 945; k++) {
            memcpy(&raw_lines[(cat_idx * 945 + k) * 14], &tmp[14 * k], 14);
            for (l = 0; l < 7; l++) {
                m = get_edge_index(tmp[14*k + 2*l], tmp[14*k + 2*l + 1]);
                L[945 * cat_idx + k] |= ((unsigned __int128)1 << m);
            }
        }
    }

    // Pattern B (#42-#173): lines through 4y (y = 6,...,D,0,...,3; 12 values) and 5x (11 each; 132 in total)
    int second_pts[12] = {6, 7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3};
    int cur_cat = 42;
    for (int b = 0; b < 12; b++) {
        int p2 = second_pts[b];
        for (int x = 0; x < 14; x++) {
            if (x == 4 || x == p2 || x == 5) continue;

            int p1_val = (4 < p2) ? 4 : p2;
            int p2_val = (4 < p2) ? p2 : 4;

            int q1_val = (5 < x) ? 5 : x;
            int q2_val = (5 < x) ? x : 5;

            for (k = 0; k < 14; k++) flag_all[k] = 1;
            flag_all[p1_val] = 0; flag_all[p2_val] = 0;
            flag_all[q1_val] = 0; flag_all[q2_val] = 0;

            a[0] = p1_val; a[1] = p2_val;
            a[2] = q1_val; a[3] = q2_val;

            n = 0;
            for (k = 0; k < 14; k++) {
                if (flag_all[k]) {
                    a[4 + n] = k;
                    n++;
                }
            }

            cat_pairs[cur_cat].p1 = p1_val; cat_pairs[cur_cat].p2 = p2_val;
            cat_pairs[cur_cat].q1 = q1_val; cat_pairs[cur_cat].q2 = q2_val;

            makemat(a, tmp);
            for (k = 0; k < 945; k++) {
                memcpy(&raw_lines[(cur_cat * 945 + k) * 14], &tmp[14 * k], 14);
                for (l = 0; l < 7; l++) {
                    m = get_edge_index(tmp[14*k + 2*l], tmp[14*k + 2*l + 1]);
                    L[945 * cur_cat + k] |= ((unsigned __int128)1 << m);
                }
            }
            cur_cat++;
        }
    }

    /* build the partner arrays from raw_lines */
    for (i = 0; i < 174 * 945; i++) {
        for (l = 0; l < 7; l++) {
            int u = raw_lines[i * 14 + 2 * l], v = raw_lines[i * 14 + 2 * l + 1];
            PART[i][u] = v; PART[i][v] = u;
        }
    }

    PV = (__m128i*)aligned_alloc(16, sizeof(__m128i)*174*945);
    for (i = 0; i < 174*945; i++) { signed char b[16]; for (int q=0;q<14;q++) b[q]=PART[i][q]; b[14]=14; b[15]=15; PV[i]=_mm_loadu_si128((const __m128i*)b); }
    { long bad=0, tot=0; uint64_t r=88172645463325252ULL;
      for (long t=0;t<2000000;t++){ r^=r<<13; r^=r>>7; r^=r<<17; int u=r%(174*945); r^=r<<13; r^=r>>7; r^=r<<17; int v=r%(174*945);
        int a1=rel_code(PART[u],PART[v]), a2=relcode_fast(PV[u],PV[v]); tot++; if(a1!=a2) bad++; }
      printf("relcode check: %ld mismatches in %ld random pairs\n", bad, tot); if(bad) exit(1); }
    // check that L_1 contains BD and has the expected relation with L_0
    if (PART[945 * 1 + L1_CAND][11] != 13 || rel_code(PART[0], PART[945 * 1 + L1_CAND]) != L1_CODE) {
        out("Error: #%d is not a line through BD in relation %d with L_0\n", L1_CAND, L1_CODE);
        exit(1);
    }
#ifdef CHECK_ONLY
    for (int q=0;q<945;q++) if (PART[945+q][11]==13) out("#%d BD code %d\n", q, rel_code(PART[0],PART[945+q]));
    exit(0);
#endif

    // --- Build the compatibility matrix C ---
    // C[(945*i+j)*174+k] bit l = 1 <=> candidate j of category i and candidate l of
    // category k share at most one edge and are not in a forbidden relation
    bitmask *C = (bitmask *) calloc ((size_t)174 * 945 * 174, sizeof(bitmask));
    if (C == NULL) {
        out("cannot allocate memory for C\n");
        exit(1);
    }

    #pragma omp parallel for schedule(dynamic) private(j,k,l)
    for (i = 0; i < 174; i++) {
        line x_line, y_line;
        for (j = 0; j < 945; j++) {
            x_line = L[945 * i + j];
            for (k = 0; k < 174; k++) {
                for (l = 0; l < 945; l++) {
                    y_line = L[945 * k + l];
                    int sh = __builtin_popcountg(x_line & y_line);
                    if (sh > 1) continue;
                    /* lines sharing at most one edge are still incompatible if their relation is
                       forbidden (codes 12-15 are checked only when sh == 0, codes 8-11 only when sh == 1) */
                    if ((sh == 0 && (FMASK & 0xF000)) || (sh == 1 && (FMASK & 0x0F00))) {
                        if (FMASK >> relcode_fast(PV[945 * i + j], PV[945 * k + l]) & 1) continue;
                    }
                    C[(945 * i + j) * 174 + k].bits[l / 128] |= ((unsigned __int128)1 << (l % 128));
                }
            }
        }
    }

    // --- Initial state (L_0 = #0, L_1 = L1_CAND) ---
    for (i = 0; i < 143; i++) e[i] = -1;

    // depth 0: candidate 0 of category #0
    e[0] = 0;
    cat_choice[0] = 0;
    used[0] = 1;
    memcpy(chosen_lines[0], &raw_lines[0], 14);
    update_covered_categories(chosen_lines[0], used);

    for (j = 1; j < 174; j++) {
        mask_and(&masks[j], &C[(945 * 0 + 0) * 174 + j]);
    }

    // depth 1: candidate L1_CAND of category #1 (124 unless (6,1) is forbidden, then 109)
    // (already checked before building C)
    e[1] = L1_CAND;
    cat_choice[1] = 1;
    used[1] = 1;
    memcpy(chosen_lines[1], &raw_lines[(1 * 945 + L1_CAND) * 14], 14);
    update_covered_categories(chosen_lines[1], used);

    for (j = 2; j < 174; j++) {
        mask_and(&masks[j], &C[(945 * 1 + L1_CAND) * 174 + j]);
    }

    rec = START_DEPTH;
    gC=C; memcpy(P_masks0,masks,sizeof(P_masks0)); memcpy(P_used0,used,174); memcpy(P_lines0,chosen_lines,sizeof(P_lines0)); memcpy(P_cat0,cat_choice,143);
    { /* tsc frequency */
      double w0=now_s(); uint64_t c0=__rdtsc(); while(now_s()-w0<0.3); double tscf=(double)(__rdtsc()-c0)/(now_s()-w0);
      printf("tsc %.4e Hz\n", tscf);
      double tprobe=atof(getenv("TPROBE")?getenv("TPROBE"):"60");
      long np=0; double sc=0,sc2=0,st=0,st2=0,scr=0,str=0,sp11=0,scl=0,sh=0,lsum=0,mx=0; long lh[144]={0};
      double bsc[10]={0}, bst[10]={0}; long bcn[10]={0};
      double tstop=now_s()+tprobe;
      #pragma omp parallel reduction(+:np,sc,sc2,st,st2,scr,str,sp11,scl,sh,lsum)
      { uint64_t rs=0x9E3779B97F4A7C15ULL^(uint64_t)(omp_get_thread_num()+1)*0xD1B54A32D192ED03ULL^(uint64_t)time(NULL);
        long lhl[144]={0}; double mxl=0, bscl[10]={0}, bstl[10]={0}; long bcnl[10]={0}; long cnt=0;
        while(now_s()<tstop){ probe_res R=probeBT(&rs); np++; sc+=R.calls; sc2+=R.calls*R.calls; st+=R.ticks; st2+=R.ticks*R.ticks;
          scr+=R.calls_rej; str+=R.ticks_rej; sp11+=R.p11; scl+=R.cls11; sh+=R.h11w; lsum+=log10(R.calls); lhl[R.leaf]++; if(R.calls>mxl) mxl=R.calls;
          bscl[cnt%10]+=R.calls; bstl[cnt%10]+=R.ticks; bcnl[cnt%10]++; cnt++; }
        #pragma omp critical
        { for(int q=0;q<144;q++) lh[q]+=lhl[q]; if(mxl>mx) mx=mxl; for(int q=0;q<10;q++){bsc[q]+=bscl[q]; bst[q]+=bstl[q]; bcn[q]+=bcnl[q];} } }
      double mc=sc/np, mt=st/np, vc=sc2/np-mc*mc, vt=st2/np-mt*mt;
      printf("probes %ld\n", np);
      printf("calls: mean %.4e se %.2e (mean log10 %.2f, max %.3e)\n", mc, sqrt(vc>0?vc/np:0), lsum/np, mx);
      printf("time : mean %.4e s (sandbox-equivalent single node work) se %.2e s\n", mt/tscf, sqrt(vt>0?vt/np:0)/tscf);
      printf("batch calls:"); for(int q=0;q<10;q++) printf(" %.2e", bsc[q]/bcn[q]); printf("\n");
      printf("batch time :"); for(int q=0;q<10;q++) printf(" %.2e", bst[q]/bcn[q]/tscf); printf("\n");
      printf("depth11 nodes %.4e, classes(S12, |Aut|=1) %.4e, ratio %.1f, mean h %.2f\n", sp11/np, scl/np, sp11/scl, sh/sp11);
      printf("with S12 rejection at depth 11: calls %.4e, time %.4e s\n", scr/np, str/np/tscf);
      printf("leaf hist:"); for(int q=0;q<144;q++) if(lh[q]) printf(" %d:%ld",q,lh[q]); printf("\n"); fflush(stdout);
    }
    if (getenv("FULL")) { double ts=now_s(); tend=1e300; timeup=0;
      search(e, cat_choice, masks, C, START_DEPTH, &rec, &count, used, chosen_lines);
      printf("FULL DFS: %ld calls in %.1f s (rec %d)\n", count, now_s()-ts, rec); fflush(stdout); }
    exit(0);

    // start the search at depth START_DEPTH
    clock_gettime(CLOCK_MONOTONIC, &t_start);
    timer_started = 1;
    search(e, cat_choice, masks, C, START_DEPTH, &rec, &count, used, chosen_lines);

    out("Total search calls: %ld\n", count);
    out("total time %.0f s\n", elapsed());

    free(C);
    if (logfp) fclose(logfp);
    return 0;
}
