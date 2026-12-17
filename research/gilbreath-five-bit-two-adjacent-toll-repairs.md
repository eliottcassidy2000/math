# Two adjacent toll reads repair the five-bit bound through 2,059,979

The [first failure and unique repair](https://github.com/eliottcassidy2000/math/blob/a9ecb15442c4231fcb8bcb686c0e3a3232543e3c/research/fermat-gilbreath-five-bit-first-toll-failure-and-six-through-20m.md) persists at the next odd prime, 2,051,923: exactly the same read, depth 3 and column 77,276 (zero-based), brings the upper score from 3 to 1. In fact it repairs *every* endpoint before 2,052,059. At that prime the repaired score is 2, while the true score is 0. A maximizing path after the first repair has exactly one underpaid sibling: value 35 at depth 3, column 77,275. Restoring the 35 in addition to the 33 brings the score at 2,052,059 down to 0 and every score through 2,059,979 to at most 1.

The additional read is unique at the first residual failure: any other read leaves that score-2 path unchanged. The two cells form the unique minimum fixed bank for the whole tested prefix. Indeed the first failure forces the 33 by the earlier single-path certificate, and with that restored the score-2 path forces the 35. This is a finite proof about correcting the observation scheme, not about a failure of Gilbreath's conjecture.

The general mechanism is a weighted path transversal. Each path with score s>1 must intersect upgraded sibling sites whose total missing charge is at least s−1. In particular, when the scores are small enough that any one missing charge suffices per path, the minimal repair is precisely a hitting set for the supports of the bad paths. A one-cell support is a mandatory read, not just a successful heuristic choice. Simply intersecting *maximizers* does not suffice for the upper certification: the forward replay must also check all paths below the original maximum that still exceed 1.

## Replay

First extend the linked path-retaining checker with scan endpoint 2052059 and arguments `2052059 5 3 77276`; the first three output values are `2 0 1`, with the sole underpaid site `3 77275 35`. Then the following forward replay independently checks the bank against the entire finite prefix. Its columns are mask, first failure (0 = none), scores at 2,051,893 / 2,051,923 / 2,052,059, and last prime. The masks 1 and 2 restore 33 and 35 respectively.
```text
0 2051893 3 3 6 2059979
1 2052059 1 1 2 2059979
2 2051893 3 3 6 2059979
3 0 1 1 0 2059979
```

```c
#include <stdio.h>
#include <stdlib.h>
#define N 2060000
static unsigned char comp[N+1];
static int p[N/2],g[N/2],f[N/2];
int main(int argc,char **argv){
 unsigned mask=argc>1?strtoul(argv[1],0,10):0;
 for(int i=3;i*i<=N;i+=2)if(!comp[i])
   for(int j=i*i;j<=N;j+=2*i)comp[j]=1;
 int n=0;
 for(int i=3;i<=N;i+=2)if(!comp[i])p[n++]=i;
 --n;
 for(int j=0;j<n;j++)f[j]=g[j]=(p[j+1]-p[j])/2-1;
 int first=0,lim=0,w0=-1,w1=-1,w2=-1;
 for(int d=0;d<n;d++){
   int endpoint=p[d+1];lim=endpoint;
   if(!first&&f[0]>1)first=endpoint;
   if(endpoint==2051893)w0=f[0];
   if(endpoint==2051923)w1=f[0];
   if(endpoint==2052059)w2=f[0];
   for(int j=0;j<n-d-1;j++){
     int a=g[j],b=g[j+1],x=a&31,y=b&31;
     if(d==3){
       if((mask&1)&&j==77276)x=a;
       if((mask&1)&&j+1==77276)y=b;
       if((mask&2)&&j==77275)x=a;
       if((mask&2)&&j+1==77275)y=b;
     }
     f[j]=f[j]-y>f[j+1]-x?f[j]-y:f[j+1]-x;
     g[j]=abs(a-b);
   }
 }
 printf("%u %d %d %d %d %d\n",mask,first,w0,w1,w2,lim);
}
```
