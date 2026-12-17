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
