# Five toll bits first fail at 2,051,893; six suffice through twenty million

Extend [Weil's low-digit census](https://github.com/eliottcassidy2000/math/blob/3e0d8f1958158796c928d76b4ca92e5724acb3c9/research/weil-gilbreath-leading-path-low-digit-frontier.md) on the actual consecutive primes. The normalized array starts at the gap from 3 to 5: a₀,j=(p_(j+1)−p_j)/2−1, p₀=3. The prime-2 leading condition is a_(r,0)∈{0,1}, as in the [normalization](https://arxiv.org/html/2607.08712v1). A path from a source to the apex pays the other child's value at every fold. Charge only the low b bits of each such sibling.

- The first failure of the **five-bit bound** is at prime **2,051,893**. Its upper bound is 3; its exact normalized value is 1 (the actual leading value is still 1). There are 9,971 bound failures through 5,000,000; the largest upper bound there is 15.
- **Six bits certify every endpoint through 20,000,000**; the last prime is 19,999,999. In the one finite triangle, the maximum upper score over the whole row is already at most one by order 161. All later rows need no reads.
- Five bits certify every endpoint through 1,000,000; for that triangle the whole row reaches the stopping condition at order 9,142. These are certificates of the finite rooted wall using truncated values, not improvements to the established raw verification record.

For a true row g and upper score row f, the update is
```
next_f[i] = max(f[i] − (g[i+1] mod 2^b), f[i+1] − (g[i] mod 2^b)).
```
The true update is the same with f=g and full sibling tolls. This proves the bound by induction. Each toll is nonnegative, so once all f≤1 that condition is forward invariant, even if our arithmetic knowledge of later g is discarded. Scores through the first failures are independent of using a larger finite triangle, since a leading cell reads its own initial contiguous prefix. Index order, not a density assumption, supplies the sharp first endpoint. The six-bit verification says nothing about an all-prime uniform digit count.

The replay prints (limit, bit count, maximum leading bound, number of failures, number of odd primes, last prime); run under an optimizing C compiler. The finite stopping order is printed separately. A newly stopped row cannot contain another failure since its maximum is at most one.

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
 int N=atoi(argv[1]), b=atoi(argv[2]), B=(1<<b)-1;
 unsigned char *z=calloc(N+1,1);
 int *p=malloc((N/2+1)*sizeof(int)), k=0;
 for(int x=2;x*x<=N;x++)if(!z[x])for(int j=x*x;j<=N;j+=x)z[j]=1;
 for(int x=3;x<=N;x+=2)if(!z[x])p[k++]=x;
 short *g=malloc(k*sizeof(short)),*f=malloc(k*sizeof(short));
 int max=1, count=0, maxg, maxf;
 for(int j=0;j<k-1;j++)f[j]=g[j]=(p[j+1]-p[j])/2-1;
 for(int n=k-1;n>0;n--){
  if(f[0]>max)max=f[0];
  if(f[0]>1&&count++<12)printf("bad %d %d %d %d\n",p[k-n],f[0],g[0],k-1-n);
  maxf=0;
  for(int j=0;j<n-1;j++){
   int a=g[j],z=g[j+1],l=f[j]-(z&B),r=f[j+1]-(a&B);
   int u=l>r?l:r;f[j]=u;if(u>maxf)maxf=u;
   const int d=a-z; g[j]=d<0?-d:d;
  }
  if(maxf<=1){printf("stopped %d\n",k-n);break;}
 }
 printf("%d %d %d %d %d %d\n",N,b,max,count,k,p[k-1]);
}
```

Commands: compile with `cc -O3 scan.c -o scan`, then run `./scan 1000000 5`, `./scan 5000000 5`, and `./scan 20000000 6`.

Three archive parallels: [the planar Jacobian completion atlas](https://github.com/eliottcassidy2000/math/blob/820d0c98934f26f947b0cded2beda52d7385ea97/07-reflections/planar-jacobian-dephasing-gain-square-row-counterexample-atlas-codex-20260818.md) distinguishes a failed observer from a counterexample; [Collatz first-hit endpoint budgets](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) keep the first actual crossing rather than a later merger; [the calibrated 37-clock](https://github.com/eliottcassidy2000/math/blob/80500250766ef0fabad62333900c79188f96663d/research/fermat-period37-three-frames-correct-common-sheet-switch.md) prices what the coarse read has lost. No infinite Gilbreath or prime-gap bound follows.


## Exact one-read repair at the first five-bit failure

One maximizing path of score 3 has exactly one underpaid toll, at **(depth 3, column 77,276)** in zero-based coordinates. The true value is 33, whose low five bits read 1. Any one-read repair must upgrade this toll: every other upgrade either misses this path or leaves its existing toll unchanged. Upgrading the named toll gives a maximum of at most one across the whole endpoint, so the repair is unique and sharp in this model.

The following independent replay stores the list of underpaid tolls on one maximizing path rather than keeping the entire path matrix. Run with arguments `2051893 5` to obtain `3 1 1 1480` and the sole maximizing-path toll `3 77276 33`. Then add `3 77276` to enforce the full toll and check that the first output number is 1. The same four rows localize a high-value read lost by digit projection; this is not a statement about other branches, later endpoints, or Gilbreath's conjecture.

```c
#include <stdio.h>
#include <stdlib.h>
typedef struct {int r,j,t,last;} Node;
int main(int argc,char**argv){
 int N=atoi(argv[1]), b=atoi(argv[2]), B=(1<<b)-1, er=argc>3?atoi(argv[3]):-1,ec=argc>4?atoi(argv[4]):-1;
 unsigned char *z=calloc(N+1,1); int *p=malloc((N/2+1)*sizeof(int)), k=0;
 for(int x=2;x*x<=N;x++)if(!z[x])for(int j=x*x;j<=N;j+=x)z[j]=1;
 for(int x=3;x<=N;x+=2)if(!z[x])p[k++]=x;
 int *v=calloc(k,sizeof(int)),*m=calloc(k,sizeof(int)); short *g=malloc(k*sizeof(short)),*f=malloc(k*sizeof(short));
 int ns=0,cap=1024;Node *L=malloc(cap*sizeof(Node));L[0]=(Node){0,0,0,0};
 for(int j=0;j<k-1;j++)f[j]=g[j]=(p[j+1]-p[j])/2-1;
 for(int n=k-1;n>1;n--){
  int d=k-1-n;
  for(int j=0;j<n-1;j++){
   int a=g[j],z=g[j+1],al=er==d&&ec==j?a:a&B,zl=er==d&&ec==j+1?z:z&B;
   int l=f[j]-zl,r=f[j+1]-al,ml=m[j]+(z>zl),mr=m[j+1]+(a>al),right=r>l||(r==l&&mr<ml),bad=right?a>al:z>zl;
   f[j]=right?r:l;m[j]=right?mr:ml;v[j]=v[j+right];
   if(bad){if(++ns==cap){cap*=2;L=realloc(L,cap*sizeof(Node));}L[ns]=(Node){d,j+1-right,right?a:z,v[j]};v[j]=ns;}
   const int diff=a-z;g[j]=diff<0?-diff:diff;
  }
 }
 printf("%d %d %d %d\n",f[0],g[0],m[0],ns);
 for(int j=v[0];j>0;j=L[j].last)printf("%d %d %d\n",L[j].r,L[j].j,L[j].t);
}
```
