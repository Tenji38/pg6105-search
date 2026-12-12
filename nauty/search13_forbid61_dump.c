/*
 * search13_forbid61_dump.c  --  The basic search of basic/search13_forbid61.c
 *                               with output of the 11 lines through 01
 *
 * This is basic/search13_forbid61.c with only the following added:
 * each time the 11 lines through the point 01 (blocks #0-#10) are all chosen,
 * these 11 lines are written to a file, one completion per line, as 77 edges
 * (11 lines x 7 edges) in hexadecimal, for example "01 23 45 ...".
 * The search itself is unchanged, so the program prints the same totals as
 * basic/search13_forbid61.c (2,782,441 calls, 26,112 completions).
 * The file is the input of nauty/k12_type4free_nauty.py --input.
 *
 * Compile: gcc -O3 -march=native -o search13_forbid61_dump search13_forbid61_dump.c
 * Run:     ./search13_forbid61_dump [FILE]     (default FILE: pencil01.txt)
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>                 /* for the elapsed time */
 
void swap (int *a, int *b){
  int c;
  c=*a;
  *a=*b;
  *b=c;
}
 
/* Return the relation of two 1-factors L1, L2 as a 4-bit code (same codes as algorithms A and B)
   0: two or more shared edges,
   8 (1000): (2,2,2,1),  9 (1001): (4,2,1),  10 (1010): (3,3,1),  11 (1011): (6,1),
   12 (1100): (3,2,2),  13 (1101): (5,2),    14 (1110): (4,3),    15 (1111): (7)
   Starting from an edge of L1, follow the edges of L1 and L2 alternately and
   extract the cycles of L1 + L2 one by one */
int rel (int L1[], int L2[]){
  int flag[7];            /* whether each edge of L1 has been visited */
  int i,j,k;
  int a,b,c,x,y,z;
  
  for (i=0;i<7;i++) {
    flag[i]=0;
  }
  
  int rem=7;              /* number of edges of L1 not yet in a cycle */
  int count=0;            /* number of cycles */
  int max=0;              /* number of edges of L1 in the longest cycle */
  k=0;                    /* number of shared edges */
  while (rem>0) {
    a=0;
    while (1) {
      if (flag[a]==0) break;
      a++;
    }
    flag[a]=1;
    a=a*2;
    x=L1[a];
    z=L1[a+1];
    for (i=1;1;i++) {     /* i: number of edges of L1 in this cycle */
      j=0;
      while (1) {
	if (L2[j]==x) break;
	j++;
      }
      y=L2[j+1-2*(j%2)];  /* partner of x in L2 */
      if (y==z && i==1) { /* shared edge */
	if (k==1) return 0;
	k++;
	rem--;
	break;
      }
      if (y==z) {         /* the cycle is closed */
	rem-=i;
	break;
      }
      j=0;
      while (1) {
	if (L1[j]==y) break;
	j++;
      }
      flag[j/2]=1;
      x=L1[j+1-2*(j%2)];  /* partner of y in L1 */
    }
    if (max<i) max=i;
    count++;
  }
  if (k==1){              /* one shared edge: the two lines meet in one point */
    if (count==2) return 11;  /* (6,1) */
    if (count==4) return 8;   /* (2,2,2,1) */
    if (max==4) return 9;     /* (4,2,1) */
    return 10;                /* (3,3,1) */
  }
  if (count==1) return 15; /* no shared edge: the two lines are disjoint. (7) */
  if (count==3) return 12; /* (3,2,2) */
  if (max==5) return 13;   /* (5,2) */
  return 14;               /* (4,3) */
}
 
/* Fix the two edges given by a[0..3] and write all 945 perfect matchings
   of the remaining 10 elements a[4..13] to L in order */
void makemat (int a[], int L[]){
  int i,j,k,l,m;
  int count=0;
 
  for (i=0;i<9;i++) {
    for (j=0;j<7;j++) {
      for (k=0;k<5;k++) {
	for (l=0;l<3;l++) {
	  for (m=0;m<14;m++) {
	    L[count*14+m]=a[m];
	  }
	  count++;
	  if (l<2) {
	    swap(&a[11],&a[12+l]);
	  }else{
	    for (m=1;m>=0;m--){
	      swap(&a[11],&a[12+m]);
	    }
	  }
	}
	if (k<4) {
	  swap(&a[9],&a[10+k]);
	}else{
	  for (m=3;m>=0;m--) {
	    swap(&a[9],&a[10+m]);
	  }
	}
      }
      if (j<6) {
	swap(&a[7],&a[8+j]);
      }else{
	for (m=5;m>=0;m--) {
	  swap(&a[7],&a[8+m]);
	}
      }
    }
    if (i<8) {
      swap(&a[5],&a[6+i]);
    }else{
      for (m=7;m>=0;m--) {
	swap(&a[5],&a[6+m]);
      }
    }
  }
}
 
/* elapsed time */
static struct timespec t_start;
static double elapsed(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t_start.tv_sec)+(t.tv_nsec-t_start.tv_nsec)*1e-9; }

/* file for the 11 lines through 01 */
static FILE *dumpfp;
static const char HEXC[] = "0123456789ABCD";

/* Write the lines L_0,...,L_10 (blocks #0-#10) as 77 edges on one line */
void dump_pencil(int L[], int e[]) {
  int d, k, n;
  for (d=0; d<=10; d++) {
    n=(945*d+e[d])*14;
    for (k=0; k<7; k++) {
      fprintf(dumpfp, "%c%c%s", HEXC[L[n+2*k]], HEXC[L[n+2*k+1]],
              (d==10 && k==6) ? "\n" : " ");
    }
  }
}

/* Print the current state (same format as algorithm B): e[0..depth] and the elapsed time */
void print_status(long count, int depth, int rec, int e[]) {
  int j;
  printf("count: %ld (depth: %d rec: %d) ", count, depth, rec);
  for (j=0;j<=depth;j++) {
    printf("%3d, ", e[j]);
  }
  printf("\n  time %.0f s\n", elapsed());
}

/* Choose the line of depth `depth` (= block number) from its 945 candidates
   e[d]: index of the candidate chosen in block d
   rec: maximum number of lines placed, count: number of calls of search
   count_11: number of times the 11 lines through 01 (L_0,...,L_10) were all chosen
   count_143: number of times all 143 lines were chosen (number of solutions) */
void search(int e[], int L[], int depth, int *rec, long *count, long *count_11, long *count_143) {
  int i,j,k;
  int m;
  int a[14], b[14];
  int n;
 
  (*count)++;
  
  for (i=0; i<945; i++) {
    e[depth]=i;
    m=0;
    n=(945*depth+i)*14;
    for (k=0;k<14;k++) {
      a[k]=L[n+k];
    }
    /* check the relation with every line L_0,...,L_{depth-1} already chosen */
    for (j=0;j<depth;j++) {
      n=(945*j+e[j])*14;
      for (k=0;k<14;k++) {
	b[k]=L[n+k];
      }
      k=rel(a,b);
      if (k==0 || k==11) {   /* two or more shared edges, or relation (6,1) */
	m++;
	break;
      }
    }
    if (m==0) {
      /* print e[0],...,e[depth] when the maximum number of lines is updated */
      if (depth+1>*rec) {
	*rec=depth+1;
	printf("new record! ");
	print_status(*count, depth, *rec, e);
      }
      /* print the current state every 100000 calls */
      if (*count%100000==0) {
	print_status(*count, depth, *rec, e);
      }
      if (depth==10) {
	/* for verification: the 11 lines through 01 (a 1-factorization of K_12) are complete */
	(*count_11)++;
	dump_pencil(L, e);
      } else if (depth==142) {
	/* all 143 lines chosen: print the solution and return */
	(*count_143)++;
	printf("solution ");
	print_status(*count, depth, *rec, e);
        return;
      }
      search(e, L, depth+1, rec, count, count_11, count_143);
    }
  }
  return;
}
 
int main(int argc, char *argv[]){
  setvbuf(stdout, NULL, _IOLBF, 0);   /* line-buffered even when redirected to a file */

  const char *dumpname = (argc > 1) ? argv[1] : "pencil01.txt";
  dumpfp = fopen(dumpname, "w");
  if (dumpfp == NULL) {
    perror(dumpname);
    exit(1);
  }
 
  int tmp[14*945];
  int a[14];
  int flag[12];
  int n;
  int rec=0;
  long count=0, count_11=0, count_143=0;
 
  int *L;                 /* L[(945*d+i)*14+...]: the i-th candidate of block d */
 
  int i,j,k;
 
  L = (int *) malloc (sizeof(int)*143*945*14);
 
  if (L==NULL) {
    printf("cannot allocate memory\n");
    exit(1);
  }
 
  /* blocks 0-10 (B_x): 1-factors containing 01 and 2x (x = 3,...,D) */
  for (i=0;i<11;i++) {
    for (k=0;k<12;k++) {
      flag[k]=1;
    }
    n=0;
    a[0]=0;
    a[1]=1;
    a[2]=2;
    a[3]=3+i;
    flag[0]=0;
    flag[1+i]=0;
    for (k=0;k<12;k++) {
      if (flag[k]==1) {
	a[4+n]=k+2;
	n++;
      }
    }
    makemat (a,tmp);
    for (k=0;k<13230;k++) {
      L[13230*i+k]=tmp[k];
    }
  }
 
  /* blocks 11-142 (B_{a,b}): 1-factors containing 0a and 1b (a = i+1, b != 0,1,a) */
  for (i=1;i<13;i++) {
    for (j=0;j<11;j++) {
      for (k=0;k<12;k++) {
	flag[k]=1;
      }
      n=0;
      a[0]=0;
      a[2]=1;
      a[1]=i+1;
      flag[i-1]=0;
      if (j<i-1) {
	a[3]=j+2;
	flag[j]=0;
      }else{
	a[3]=j+3;
	flag[j+1]=0;
      }
      for (k=0;k<12;k++) {
	if (flag[k]==1){
	  a[4+n]=k+2;
	  n++;
	}
      }
      makemat (a,tmp);
      for (k=0;k<13230;k++) {
	L[13230*(i*11+j)+k]=tmp[k];
      }
    }
  }
 
  int e[143];
 
  for (i=0;i<143;i++) {
    e[i]=-1;
  }
 
  e[0]=0;                 /* fix L_0 = {01,23,45,67,89,AB,CD} */
 
  rec=1;                  /* start at depth 1 with the single line L_0 placed */
 
  clock_gettime(CLOCK_MONOTONIC,&t_start);
  search(e, L, 1, &rec, &count, &count_11, &count_143);
 
  printf("Total search calls: %ld\n", count);
  printf("total time %.0f s\n", elapsed());
  printf("(max lines: %d, solutions: %ld, times 11 lines through 01 were chosen: %ld)\n", rec, count_143, count_11);
  fclose(dumpfp);
  printf("the 11 lines through 01 were written to %s (%ld lines)\n", dumpname, count_11);
 
  free(L);
  
}