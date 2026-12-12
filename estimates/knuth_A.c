/* knuth_time_A_v1_20261126.c
 * Time-weighted Knuth estimator for algorithm A (search13_bit2_forbid2.c), L_0 = #0, L_1 = #124.
 * probeAT() repeats search() node by node (copy of the later masks and forward checking with
 * early exit for every candidate) and measures the work of each node with rdtsc.
 * Same outputs as knuth_time_B_v1_20261126.c (calls, time, depth-11 isomorph-rejection estimate).
 * Build: gcc -O3 -march=native -fopenmp -DFORBID_CODES=13 -o kAt_13 knuth_time_A_v1_20261126.c -lm
 * Run:   OMP_NUM_THREADS=2 TPROBE=180 ./kAt_13      (FULL=1 also runs the complete search)
 */
/*
 * search13_bit2_forbid2.c  --  Search algorithm A for a partial geometry pg(6,10,5)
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
 *     At compile time: gcc -O3 -march=native -DFORBID_CODES="15,9" search13_bit2_forbid2.c
 *
 * Blocks (search order)
 *   Every line contains exactly one of the following pairs of disjoint edges, and every
 *   such pair lies in exactly one line, so the 143 lines are split into 143 blocks of
 *   945 candidates each (one line per block):
 *     block #0  - #10  : lines through 01 and 2x          (x = 3,...,D)
 *     block #11 - #142 : lines through 0x and 1y          (x = 2,...,D; y != 0,1,x)
 *   Blocks are filled in this fixed order (one line per depth).
 *   Forward checking: after a line is placed, the candidate set of every later block is
 *   intersected with the compatibility matrix C; the branch is cut as soon as some
 *   candidate set becomes empty.
 *
 * Fixed lines (without loss of generality)
 *   L_0 = {01,23,45,67,89,AB,CD} (candidate #0 of block #0).
 *   If code 11 = (6,1) is not forbidden, the second line is fixed as
 *   L_1 = {01,24,36,58,7A,9C,BD} (candidate #124 of block #1), which is in relation
 *   (6,1) with L_0, and the search starts at depth 2.  This is justified because every
 *   pg(6,10,5) contains two lines in relation (6,1) (shown by a separate exhaustive
 *   search).  If (6,1) is forbidden, L_1 is not fixed and the search starts at depth 1.
 *
 * Output
 *   Everything printed to the screen is also appended to LOG_FILE.
 *   The current state is printed every 10,000,000 calls, on each new record and for a
 *   solution, in the same format and at the same timing as algorithm B:
 *     count: <calls> (depth: <d> rec: <lines>)   e[0], e[1], ..., e[d],
 *       time <s> s, progress <estimate>
 *   The state is printed right after a candidate e[d] passes forward checking, so all of
 *   e[0..d] belong to the current branch.  The periodic line is printed when the number
 *   of calls is a multiple of 10,000,000.  If that call has no candidate that passes,
 *   the number of calls does not change until the next candidate passes (possibly at a
 *   smaller depth), and the line is printed there; so no multiple is skipped.
 *   Pressing Ctrl+C asks for confirmation before exiting; the timer is paused meanwhile.
 *
 * Compile (GCC 14 or later is required for __builtin_popcountg):
 *   gcc -O3 -march=native -o search13_bit2_forbid2 search13_bit2_forbid2.c
 *   The compatibility matrix C needs about 2.5 GB of memory.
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
#define LOG_FILE "kAt_log.txt"
static FILE *logfp = NULL;
static void out(const char *fmt, ...){
  va_list ap;
  va_start(ap, fmt); vprintf(fmt, ap); va_end(ap);
  if (logfp){ va_start(ap, fmt); vfprintf(logfp, fmt, ap); va_end(ap); }
}

static const int forbid_list[] = { FORBID_CODES };
static int FMASK = 0;                    /* bit c is set <=> relation code c is forbidden */
static int START_DEPTH = 2;              /* depth at which the search starts (1 if L_1 is not fixed) */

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
  if (FMASK>>11 & 1) START_DEPTH = 1;
}

typedef unsigned __int128 line;
typedef unsigned char byte;

typedef struct {
    unsigned __int128 bits[8];
} bitmask;

/* ===== Partner array of each line (PART[line][x] = partner of vertex x) and relation codes ===== */
static signed char PART[945*143][14];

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
/* Print the current state (same format as algorithm B): count, depth, rec, e[0..depth],
   then the elapsed time and the progress estimate on the next line */
static void print_status(long count, int depth, int rec, const short e[]){
  out("count: %ld (depth: %d rec: %d) ", count, depth, rec);
  for (int j=0;j<=depth;j++) out("%3d, ", e[j]);
  out("\n  time %.0f s, progress %.3e\n", elapsed(), progress(depth));
}
static inline int popcount_mask(const bitmask *m){ int c=0;
  for (int k=0;k<8;k++) c += __builtin_popcountll((uint64_t)m->bits[k]) + __builtin_popcountll((uint64_t)(m->bits[k]>>64));
  return c; }


/* ===== fast relation code with SSSE3 ===== */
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
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static inline uint64_t xs64(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; return *s=x; }
static bitmask *gC; static bitmask P_masks0[143];

void swap (char *a, char *b){
  char c;
  c=*a;
  *a=*b;
  *b=c;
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

inline void mask_and(bitmask *dest, const bitmask *allowed) {
    for (int k=0;k<8;k++) {
        dest->bits[k] &= allowed->bits[k];
    }
}

inline int is_empty(bitmask *mask) {
    for (int k=0;k<8;k++) {
        if (mask->bits[k] != 0) return 0;
    }
    return 1;
}


typedef struct { double calls, ticks, calls_rej, ticks_rej, p11, cls11, h11w; int leaf; } probe_res;
static probe_res probeAT(uint64_t *rs){
  probe_res R; memset(&R,0,sizeof R);
  bitmask masks[143]; memcpy(masks,P_masks0,sizeof masks);
  short e[143]; e[0]=0; e[1]=124;
  int depth=2; double prod=1, rejw=1.0; R.calls=1; R.calls_rej=1;
  for(;;){
    uint64_t t0=__rdtsc();
    volatile int ndv=popcount_mask(&masks[depth]); (void)ndv;
    bitmask current = masks[depth];
    int d=0, chosen=-1;
    for (short i=0;i<945;i++){
      if (!((current.bits[i/128] >> (i%128))&1)) continue;
      bitmask next_masks[143];
      memcpy(&next_masks[depth + 1], &masks[depth + 1], sizeof(bitmask)*(143-(depth+1)));
      int p=1;
      for (int j=depth+1;j<143;j++){ mask_and(&next_masks[j], &gC[(945*depth+i)*143+j]); if (is_empty(&next_masks[j])) { p=0; break; } }
      if (p){ d++; if (xs64(rs)%d==0) chosen=i; }
    }
    double dt=(double)(__rdtsc()-t0);
    R.ticks += prod*dt; R.ticks_rej += prod*rejw*dt;
    if (d==0){ R.leaf=depth; return R; }
    for (int j=depth+1;j<143;j++) mask_and(&masks[j], &gC[(945*depth+chosen)*143+j]);
    e[depth]=chosen;
    prod*=d; R.calls+=prod; R.calls_rej+=prod*rejw;
    depth++;
    if (depth==11){
      int h=0;
      for(int a=0;a<11;a++) for(int b=a+1;b<11;b++) if (rel_code(PART[945*a+e[a]], PART[945*b+e[b]])==11) h++;
      rejw=1.0/(24.0*h); R.p11=prod; R.cls11=prod*rejw; R.h11w=prod*h; R.calls_rej += prod*rejw - prod;
    }
    if (depth==143){ R.leaf=143; return R; }
  }
}

void search(short e[], bitmask masks[], bitmask C[], byte depth, byte *rec, long *count) {
  short i;
  byte j;
  byte k;
  (*count)++;
  if (sigint_flag) confirm_exit();    /* ask for confirmation if Ctrl+C was pressed */
  nd_[depth]=popcount_mask(&masks[depth]); rk_[depth]=0;   /* record progress */

  bitmask current = masks[depth];
  int r=0;                                                   /* rank of the current candidate */

  for (i=0;i<945;i++){
    if (!((current.bits[i/128] >> (i%128))&1)) continue;
    rk_[depth]=r++;

    bitmask next_masks[143];

    memcpy(&next_masks[depth + 1], &masks[depth + 1], sizeof(bitmask)*(143-(depth+1)));

    byte p=1;

    for (j=depth+1;j<143;j++) {
      mask_and(&next_masks[j], &C[(945*depth+i)*143+j]);
      if (is_empty(&next_masks[j])) {
	p=0;
        break;
      }
    }

    if(p){
      e[depth]=i;
      if (depth+1>*rec) {
	*rec=depth+1;
	out("new record! ");
	print_status(*count, depth, *rec, e);
      }
      /* print the current state every 10,000,000 calls (same timing as algorithm B) */

      if (depth==142) {
	out("solution ");
	print_status(*count, depth, *rec, e);
	return;
      }
      search(e, next_masks, C, depth+1, rec, count);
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

  int i,j,k,l,m,n;

  line L[945*143];

  byte rec=1;
  long count=0;
  g_count = &count; g_rec = &rec;      /* used when stopped by Ctrl+C */

  short e[143];
  bitmask masks[143];

  memset(masks, 0, sizeof(bitmask) * 143);

  for (i=0;i<143;i++){
    for (j=0;j<945;j++){
      masks[i].bits[j/128] |= ((unsigned __int128)1 << j%128);
    }
  }

  for (i=0;i<945*143;i++){
    L[i]=0;
  }

  /* blocks #0-#10: lines through 01 and 2x (x = 3,...,D) */
  for (i=0;i<11;i++){
    for (k=0;k<12;k++){
      flag[k]=1;
    }
    n=0;
    a[0]=0;
    a[1]=1;
    a[2]=2;
    a[3]=3+i;
    flag[0]=0;
    flag[1+i]=0;
    for (k=0;k<12;k++){
      if (flag[k]==1){
	a[4+n]=k+2;
	n++;
      }
    }
    makemat (a,tmp);
    for (k=0;k<945;k++){
      for (l=0;l<7;l++){
	m=12*tmp[14*k+2*l]-tmp[14*k+2*l]*(tmp[14*k+2*l]-1)/2+tmp[14*k+2*l+1]-1;
	L[945*i+k] |= ((unsigned __int128)1 << m);
	PART[945*i+k][(int)tmp[14*k+2*l]]=tmp[14*k+2*l+1];
	PART[945*i+k][(int)tmp[14*k+2*l+1]]=tmp[14*k+2*l];
      }
    }
  }

  /* blocks #11-#142 (block 11*i+j): lines through 0x and 1y, x = i+1, y != 0,1,x */
  for (i=1;i<13;i++){
    for (j=0;j<11;j++){
      for (k=0;k<12;k++){
	flag[k]=1;
      }
      n=0;
      a[0]=0;
      a[2]=1;
      a[1]=i+1;
      flag[i-1]=0;
      if (j<i-1){
	a[3]=j+2;
	flag[j]=0;
      }else{
	a[3]=j+3;
	flag[j+1]=0;
      }
      for (k=0;k<12;k++){
	if (flag[k]==1){
	  a[4+n]=k+2;
	  n++;
	}
      }
      makemat (a,tmp);
      for (k=0;k<945;k++){
	for (l=0;l<7;l++){
	  m=12*tmp[14*k+2*l]-tmp[14*k+2*l]*(tmp[14*k+2*l]-1)/2+tmp[14*k+2*l+1]-1;
	  L[945*(i*11+j)+k] |= ((unsigned __int128)1 << m);
	  PART[945*(i*11+j)+k][(int)tmp[14*k+2*l]]=tmp[14*k+2*l+1];
	  PART[945*(i*11+j)+k][(int)tmp[14*k+2*l+1]]=tmp[14*k+2*l];
	}
      }
    }
  }

  /* Compatibility matrix C:
     C[(945*i+j)*143+k] bit l = 1 <=> candidate j of block i and candidate l of block k
     share at most one edge and are not in a forbidden relation */
  bitmask *C;
  PV = (__m128i*)aligned_alloc(16, sizeof(__m128i)*143*945);
  for (i = 0; i < 143*945; i++) { signed char b[16]; for (int q=0;q<14;q++) b[q]=PART[i][q]; b[14]=14; b[15]=15; PV[i]=_mm_loadu_si128((const __m128i*)b); }
  { long bad=0, tot=0; uint64_t r=88172645463325252ULL;
    for (long t=0;t<2000000;t++){ r^=r<<13; r^=r>>7; r^=r<<17; int u=r%(143*945); r^=r<<13; r^=r>>7; r^=r<<17; int v=r%(143*945);
      int a1=rel_code(PART[u],PART[v]), a2=relcode_fast(PV[u],PV[v]); tot++; if(a1!=a2) bad++; }
    printf("relcode check: %ld mismatches in %ld random pairs\n", bad, tot); if(bad) exit(1); }

  C = (bitmask *) calloc (143*945*143,sizeof(bitmask));

  if (C==NULL) {
    out("cannot allocate memory for C\n");
    exit(1);
  }

  #pragma omp parallel for schedule(dynamic) private(j,k,l)
  for (i=0;i<143;i++){
    for (j=0;j<945;j++){
      line x=L[945*i+j];
      for (k=0;k<143;k++){
	for (l=0;l<945;l++){
	  line y=L[945*k+l];
	  int sh=__builtin_popcountg(x & y);
	  if (sh>1) continue;
	  /* lines sharing at most one edge are still incompatible if their relation is
	     forbidden (codes 12-15 are checked only when sh == 0, codes 8-11 only when sh == 1) */
	  if ((sh==0 && (FMASK & 0xF000)) || (sh==1 && (FMASK & 0x0F00))) {
	    if (FMASK >> relcode_fast(PV[945*i+j],PV[945*k+l]) & 1) continue;
	  }
	  C[(945*i+j)*143+k].bits[l/128] |= ((unsigned __int128)1 << l%128);
	}
      }
    }
  }

  for (i=0;i<143;i++){
    e[i]=-1;
  }

  e[0]=0;                               /* L_0 = candidate #0 of block #0 */

  for (int j=0+1;j<143;j++) {
      mask_and(&masks[j], &C[(945*0+0)*143+j]);
      }

  if (START_DEPTH==2) {                 /* fix L_1 only when (6,1) is not forbidden */
    e[1]=124;                           /* L_1 = candidate #124 of block #1, (6,1) with L_0 */
    for (int j=1+1;j<143;j++) {
      mask_and(&masks[j], &C[(945*1+124)*143+j]);
    }
  }

  gC=C; memcpy(P_masks0, masks, sizeof(P_masks0));
  { double w0=now_s(); uint64_t c0=__rdtsc(); while(now_s()-w0<0.3); double tscf=(double)(__rdtsc()-c0)/(now_s()-w0);
    printf("tsc %.4e Hz\n", tscf);
    double tprobe=atof(getenv("TPROBE")?getenv("TPROBE"):"60");
    long np=0; double sc=0,sc2=0,st=0,st2=0,scr=0,str=0,sp11=0,scl=0,sh=0,lsum=0,mx=0; long lh[144]={0};
    double bsc[10]={0}, bst[10]={0}; long bcn[10]={0};
    double tstop=now_s()+tprobe;
    #pragma omp parallel reduction(+:np,sc,sc2,st,st2,scr,str,sp11,scl,sh,lsum)
    { uint64_t rs=0x9E3779B97F4A7C15ULL^(uint64_t)(omp_get_thread_num()+1)*0xD1B54A32D192ED03ULL^(uint64_t)time(NULL);
      long lhl[144]={0}; double mxl=0, bscl[10]={0}, bstl[10]={0}; long bcnl[10]={0}; long cnt=0;
      while(now_s()<tstop){ probe_res R=probeAT(&rs); np++; sc+=R.calls; sc2+=R.calls*R.calls; st+=R.ticks; st2+=R.ticks*R.ticks;
        scr+=R.calls_rej; str+=R.ticks_rej; sp11+=R.p11; scl+=R.cls11; sh+=R.h11w; lsum+=log10(R.calls); lhl[R.leaf]++; if(R.calls>mxl) mxl=R.calls;
        bscl[cnt%10]+=R.calls; bstl[cnt%10]+=R.ticks; bcnl[cnt%10]++; cnt++; }
      #pragma omp critical
      { for(int q=0;q<144;q++) lh[q]+=lhl[q]; if(mxl>mx) mx=mxl; for(int q=0;q<10;q++){bsc[q]+=bscl[q]; bst[q]+=bstl[q]; bcn[q]+=bcnl[q];} } }
    double mc=sc/np, mt=st/np, vc=sc2/np-mc*mc, vt=st2/np-mt*mt;
    printf("probes %ld\n", np);
    printf("calls: mean %.4e se %.2e (mean log10 %.2f, max %.3e)\n", mc, sqrt(vc>0?vc/np:0), lsum/np, mx);
    printf("time : mean %.4e s se %.2e s\n", mt/tscf, sqrt(vt>0?vt/np:0)/tscf);
    printf("batch calls:"); for(int q=0;q<10;q++) printf(" %.2e", bsc[q]/bcn[q]); printf("\n");
    printf("batch time :"); for(int q=0;q<10;q++) printf(" %.2e", bst[q]/bcn[q]/tscf); printf("\n");
    printf("depth11 nodes %.4e, classes(S12, |Aut|=1) %.4e, ratio %.1f, mean h %.2f\n", sp11/np, scl/np, sp11/scl, sh/sp11);
    printf("with S12 rejection at depth 11: calls %.4e, time %.4e s\n", scr/np, str/np/tscf);
    printf("leaf hist:"); for(int q=0;q<144;q++) if(lh[q]) printf(" %d:%ld",q,lh[q]); printf("\n"); fflush(stdout);
  }
  if (getenv("FULL")) { double ts=now_s();
    search(e, masks, C, START_DEPTH, &rec, &count);
    printf("FULL DFS: %ld calls in %.1f s (rec %d)\n", count, now_s()-ts, rec); fflush(stdout); }
  exit(0);

  clock_gettime(CLOCK_MONOTONIC,&t_start);
  timer_started = 1;
  search(e, masks, C, START_DEPTH, &rec, &count);

  out("Total search calls: %ld\n",count);
  out("total time %.0f s\n", elapsed());

  free(C);
  if (logfp) fclose(logfp);
  return 0;
}
