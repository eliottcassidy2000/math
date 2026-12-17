# The terminal reset checks through actual prime 1,499,977

I extended the [fixed-prefix terminal reset](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) and the [actual-prime census through 699,967](https://github.com/eliottcassidy2000/math/blob/43638b134e9e41a14c90efe0dca22bc103bb4148/research/gilbreath-terminal-reset-necessity-and-last-height-three-hole.md). Both the right-edge suffix inequalities and the actual next-prime inequality pass at **every append depth 2–114,154**, ending at prime **1,499,977**. The direct wall update also returns 1 at each depth (including depth 1). Indexing starts at depth zero for prime 2.

On the new range of append depths 56,543–114,154, the minimum slack (S+1-q) was **55,872**, at depth **56,605**, with actual next prime **700,837**. Thus the next prime in this range is never even close to the upper reset cutoff. The suffix inequalities and the next-prime inequality are separate tests; the data do not establish either universally. A separate JavaScript replay gave the same pass through 999,983 (depth 78,497).

For the fixed-prefix fold, the [sharp deficit envelope](https://github.com/eliottcassidy2000/math/blob/548c3f52ae541d5bac260d5d3dc3b7a2f340e681/research/littlewood-gilbreath-exact-terminal-reset-deficit-envelope.md) distinguishes legitimate q>c₀ from an impossible repeat: only the first even driver's possible maximum loses two units. An interval restricted by an independent next-gap bound can also be propagated exactly without requiring full reset. The present run checked the stronger unrelaxed suffix condition, not merely the strictly increasing version.

## Replay

Compile the following with a C99-or-later compiler, for example `cc -O3 reset.c -o reset && ./reset`. No external data files or probabilistic primality checks are used. The in-place fold only overwrites a driver after saving its authentic previous value. Its running tail sum removes that driver before comparing to the suffix; its running new sum includes the appended prime and all new edge entries. The replay uses a 64-bit running sum.

```c
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#ifndef N
#define N 1500000
#endif
int main(void){
unsigned char *C=calloc((size_t)N+1,1);
int *P=malloc((N/2+1)*sizeof(*P));
for(int p=2;p*p<=N;++p) if(!C[p]) for(int x=p*p;x<=N;x+=p) C[x]=1;
int n=1; P[0]=2; for(int p=3;p<=N;p+=2) if(!C[p]) P[n++]=p;
int *R=calloc(n,sizeof(*R));R[0]=2;
long long min=LLONG_MAX,oldsum=2; int md=0;
for(int d=1;d<n;++d){
 int q=P[d],x=q; long long s=q,tail=oldsum-R[0],slack=oldsum+1-q;
 if(d>=2 && slack<0){printf("GAP %d %d %lld\n",d,q,oldsum);return 1;}
 if(d>56542 && slack<min) min=slack,md=d;
 for(int j=0;j<d;++j){
  int old=R[j];
  R[j]=x;
  x=abs(x-old);
  s+=x;
  if(j){tail-=old;if (old>tail+1) {printf("SUFFIX %d %d %d %d %lld %d\n",d,q,j,old,tail,x);return 1;}}
 }
 if(x!=1){printf("WALL %d %d %d\n",d,q,x);return 1;}
 R[d]=x; oldsum=s;
 if(d==78497) {printf("PASS depth=%d prime=%d margin=%lld marginDepth=%d marginPrime=%d\n",d,q,min,md,P[md]);fflush(stdout);}
}
printf("PASS depth=%d prime=%d margin=%lld marginDepth=%d marginPrime=%d\n",n-1,P[n-1],min,md,P[md]);
free(C);free(P);free(R);
return 0;
}
```

The live output was:

```
PASS depth=78497 prime=999983 margin=55872 marginDepth=56605 marginPrime=700837
PASS depth=114154 prime=1499977 margin=55872 marginDepth=56605 marginPrime=700837
```
