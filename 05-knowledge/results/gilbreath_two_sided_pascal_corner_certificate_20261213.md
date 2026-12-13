# A middle-out Gilbreath certificate: parity path plus the missing turn test

Use nonnegative integer half-gaps a_j=(p_(j+3)−p_(j+2))/2, with p₁=2,
and D a=|a_j−a_(j+1)|. Gilbreath asks that (D^t a)_0≤1 for all t:
the initial left difference is 1, and while it stays 1 its next value
is |1−2(D^t a)_0|. Thus orange means a value ≥2 in this half-gap chart.
This work gives sufficient finite certificates, not a proof at all depths.

## Both endpoints, arbitrary interleaving

For an orange child, follow the parent with larger value. Its sibling
is a nonnegative integer toll, exactly the height lost on that edge.
The choice is unique (equal parents give zero). Every orange ancestry
path thus has an exact budget: seed height minus terminal height is
the sum of sibling tolls.

Fix in advance any sequence of left and right expansions of an
ancestral interval, starting from one marked seed. The interval grows
by one newly exposed top slot at each step; the sibling is the other
parent, so its top window contains that new slot with coefficient one
in the Pascal parity rule. Every other coefficient is at a previously
read slot. The map from the top parity word to seed parity followed
by successive sibling parities is therefore unit triangular in the
middle-out order. This works with arbitrary interleaving, not just a
one-sided scan. It is the exact binary transfer. No claim is made
that it preserves sibling magnitudes.

For a seed of height H, reaching threshold h≥2 along r steps requires
at most H−h ones in the r sibling parity outputs. At most
Σ_(j≤H−h) binom(r,j) top parity strings with the fixed root parity
can possibly survive that route. This count is exact for a straight
path from a marked spike with arbitrary binary flank: each sibling
is a binary difference within that flank, so is its parity exactly.
For two straight flanks you can read the two weights independently, or
read every partial sum when future tests can stop at either end. The
two complete partial-sum streams recover every bit by Pascal inversion.
A weight report and a reusable full interface are different objects.
Compare [the guarded all-height seam report](https://github.com/eliottcassidy2000/math/commit/273fbfdfa3661b110dfe2f403b0ceee6a213878e)
and [cross-shell AMM 12592](https://github.com/eliottcassidy2000/math/commit/37e12e6767487e115eba8d82268d5591ebc83940):
the latter illustrates why preserving only separate shell summaries
can erase a joint cancellation.

## The corner that parity alone misses

For three old entries l,m,r the two-step output is
||l−m|−|m−r||≤|l−r|. In particular a left/right or right/left turn
through a hot center cannot stay orange if its two outer entries
differ by at most one. This does not require them to have small
absolute heights. Adjacent hot-path sheets cannot therefore be
tested independently.

There is a stronger exact one-spike law. Start with an arbitrary
left binary flank and a spike at index c, with its immediate right
neighbor a bit. Along the ray expanding left, write X_t=(D^t a)_(c−t)
and Y_t=(D^t a)_(c−t+1), and b_t=(D^t a)_(c−t−1). As long as the ray
stays orange, X_(t+1)=X_t−b_t and Y_(t+1)=|X_t−Y_t|. Hence

    Y_(2k) = Y_0 XOR b_0 XOR b_2 XOR ... XOR b_(2k−2),
    Y_(2k+1) = X_(2k) − Y_(2k).

The two-step identity is Y_(2k+2)=|Y_(2k)−b_(2k)|. A first turn
after an odd number of straight steps is always cold; after an even
number of straight steps its entire extra toll is the displayed bit.
The reflected statement covers a ray expanding right.

More generally, if one parity class starts binary, sampling that
class every two rounds gives its exact decimated Rule 90 evolution
regardless of what is on the other rail. Indeed for binary l,r and
integer m, the two-step value equals |l−r|: no integer lies strictly
between 0 and 1. If the first rail is identically zero the other rail
evolves by decimated **integer** absolute differences, not just parity.
Thus interleaving zeros with a coarse tape doubles its first
left-edge failure time exactly (the left edge is copied at odd rounds).
This exhibits arbitrarily delayed failures on non-prime tapes; it
does not contradict the prime-specific picture.

## Pair caps have a finite exact update

Represent one marginal by the complete parity interval [p,U] with
step two, using only that the true value lies in the interval. For
one step, the largest output over two such marginals is
max(U_l−p_r,U_r−p_l). For two steps use the three marginals together:
for fixed middle m, the maximum of ||l−m|−|m−r|| is the larger of
farthest-left minus nearest-right and farthest-right minus nearest-left.
For fixed l,r, the function of m equals |l−r| off [min(l,r),max(l,r)]
and |2m−l−r| inside. Thus it has its maximum on a middle interval at
one of the middle endpoints, even on the discrete parity grid.
Taking these two maxima gives the exact two-step box upper bound.
At each site take the smaller of the one-step and two-step caps.
This remains a bounded local update and never assumes that the three
actual entries independently attain their marginal extremes.

On the actual initial primes, the one-step-only relaxation first
falsely allows orange at depth 8 (prime through 31). Its only
surviving formal route starts at zero-based gap index 7 and has word
LRLLLLLL with parity tolls 00000001. The turn is spurious: the outer
top gap caps/parities there are {0,2} and {1}, giving two-step
output at most one for every allowed value of the middle. The
paired cap removes that route. This is an explicit instance of a
two-sided staircase corner correcting information that an arbitrary
single-path Rule 90 read misses.

## The exact change of chart across a square

From any old cell with parity z, let p,q be the first-left and
first-right sibling bits. The path charts for left-then-right and
right-then-left read respectively (p,z XOR q) and (q,z XOR p).
Equivalently (u,v)↦(v XOR z,u XOR z). The charts glue and give
identical terminal parity; their two-bit toll weights are nevertheless
related by w↦2−w when z=1. Over the integers the two readouts of the
diamond are tied by the corner bound above, not by independently
adding the two binary tolls. These are explicit two-entry tables
for the two marked orders; the shared center is not disposable data.

## A second dyadic guard, independent of ambient height

Assume parity class 1 is binary at the starting row. At every even
depth it stays binary, by the decimated rule. If, in addition, one
of the two residue classes of the even rail modulo 4 has cap M≥2
initially, that class stays capped by M at every depth divisible by 4.

For the inductive four-step check the five inputs have values
a,ε,b,η,c with ε,η binary, a,c≤M, and b arbitrary. After two steps
the two relevant values are
F(a,b;ε)=||a−ε|−|b−ε|| and F(b,c;η).
If b≤1 both lie in [0,M]. If b≥2, each can be written |b−s| with
s=ε+|a−ε| or η+|c−η| in [0,M], so their absolute difference is
at most M. This proves the four-step guard. For one nonbinary spike
surrounded by bits, every odd-offset rail at even times has cap 1;
the rail two beyond the spike has cap 2 at times divisible by 4.
The guard promises at most 2, not a binary value.

## Finite arithmetic audit

The paired bound certifies every left half-gap edge from depths 0
through 27,719. At depth 27,720 it returns cap 2, not an actual
violation. This is the first failure of the certificate, not a
failure of Gilbreath. The row four levels above that boundary
starts with four certified ones, then an odd entry capped at 3.
This identifies the next missing joint magnitude read. See also
[Chase–Hunter–Tao, §1.4](https://arxiv.org/html/2607.08712v1#S1.SS4)
for a different deterministic reduction to long trap blocks under
a gap-size hypothesis, and [Euler's even-trap reconstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/a072b3721a757159f11ec2ba50c45a01fafa5e41)
for a middle-out parity test on those blocks. Neither result says
that a bounded cap alphabet alone is enough for primes.

The C99 replay uses caps and parity only after initialization, not
the true magnitude triangle:
```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 32768
#define X 450000
static uint8_t s[X+1],p[3][N];
static int P[N+2],u[3][N];
static inline int mx(int a,int b){return a>b?a:b;}
static inline int mn(int a,int b){return a<b?a:b;}
static inline int near(int l,int h,int m){return m<l?l-m:m>h?m-h:(m-l)&1;}
static inline int dest(int a,int b,int c,int d,int m){return mx(mx(abs(a-m),abs(b-m))-near(c,d,m),mx(abs(c-m),abs(d-m))-near(a,b,m));}
int main(void){
 int n=0;for(int i=2;i<=X&&n<N+2;i++)if(!s[i]){P[n++]=i;if(i<=X/i)for(int j=i*i;j<=X;j+=i)s[j]=1;}
 if(n!=N+2)return 1;
 for(int i=0;i<N;i++){u[0][i]=(P[i+2]-P[i+1])/2;p[0][i]=u[0][i]&1;}
 int first=-1, count=0;
 for(int t=1;t<N;t++){
   int h=t%3,l=(t+2)%3,k=(t+1)%3;
   for(int i=0;i<N-t;i++){
    int m=mx(u[l][i]-p[l][i+1],u[l][i+1]-p[l][i]);
    if(t>1){int a=p[k][i],b=u[k][i],c=p[k][i+2],d=u[k][i+2];m=mn(m,mx(dest(a,b,c,d,p[k][i+1]),dest(a,b,c,d,u[k][i+1])));}
    p[h][i]=p[l][i]^p[l][i+1];u[h][i]=m;
    if((m&1)!=p[h][i])return 2;
   }
   if(u[h][0]>1){if(first<0)first=t;count++; if(count<10)printf("fail %d %d\n",t,u[h][0]);}
 }
 printf("N=%d last_prime=%d first=%d count=%d\n",N,P[N+1],first,count);
}
```

Expected: first=27720 in this 32,768-half-gap run (last prime 386119).

## Mixed-height staircase repair at the first failed cap

Do not increase the cone width everywhere. When a paired cap is still
orange in a 24-column band and at depth at least 27,000, try deeper
cones of heights 3 through 8 in order. Evaluate a cone only when the
Cartesian product of its ancestor parity intervals has size at most
256. Each evaluated maximum is exact over that local box, and can only
tighten a valid upper bound. If the maximum is already as large as
the old cap, no improvement is possible and the search may stop.

This repairs the failure at 27,720 and certifies every depth through
33,358. The first remaining cap of 2 appears at depth 33,359 (ending
prime 393571). This is a sound finite guarded inference, not an
all-depth result. The widths are deliberately unequal across the
diagram: only unresolved cells pay for the older rows.

C99 replay:
```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#ifndef N
#define N 40000
#endif
#define X 500000
#define K 8
static uint8_t s[X+1],p[K+1][N];
static int P[N+2],u[K+1][N];
static inline int mx(int a,int b){return a>b?a:b;}
static inline int mn(int a,int b){return a<b?a:b;}
static inline int near(int l,int h,int m){return m<l?l-m:m>h?m-h:(m-l)&1;}
static inline int dest(int a,int b,int c,int d,int m){return mx(mx(abs(a-m),abs(b-m))-near(c,d,m),mx(abs(c-m),abs(d-m))-near(a,b,m));}
static void box(int k,int j,int *z,const uint8_t *lo,const int *hi,int *best,int stop){
 if(*best>=stop)return;
 if(j==k+1){
   int t[9];for(int i=0;i<=k;i++)t[i]=z[i];
   for(int h=k;h>0;h--)for(int i=0;i<h;i++)t[i]=abs(t[i]-t[i+1]);
   *best=mx(*best,t[0]);return;
 }
 for(int v=lo[j];v<=hi[j];v+=2){z[j]=v;box(k,j+1,z,lo,hi,best,stop);}
}
int main(void){
 int n=0;for(int i=2;i<=X&&n<N+2;i++)if(!s[i]){P[n++]=i;if(i<=X/i)for(int j=i*i;j<=X;j+=i)s[j]=1;}
 if(n!=N+2)return 1;
 for(int i=0;i<N;i++){u[0][i]=(P[i+2]-P[i+1])/2;p[0][i]=u[0][i]&1;}
 int first=-1, count=0;
 for(int t=1;t<N;t++){
   int h=t%(K+1),l=(t+K)%(K+1),k=(t+K-1)%(K+1);
   for(int i=0;i<N-t;i++){
    int m=mx(u[l][i]-p[l][i+1],u[l][i+1]-p[l][i]);
    if(t>1){int a=p[k][i],b=u[k][i],c=p[k][i+2],d=u[k][i+2];m=mn(m,mx(dest(a,b,c,d,p[k][i+1]),dest(a,b,c,d,u[k][i+1])));}
    p[h][i]=p[l][i]^p[l][i+1];
    if(m>1&&i<24&&t>=27000)for(int d=3;d<=K&&d<=t&&m>1;d++){
      int k0=(t-d)%(K+1),product=1;
      for(int j=0;j<=d&&product<=256;j++)product*=1+(u[k0][i+j]-p[k0][i+j])/2;
      if(product<=4096){int z[9],f=0;box(d,0,z,p[k0]+i,u[k0]+i,&f,m);m=mn(m,f);}
    }
    u[h][i]=m;
    if((m&1)!=p[h][i])return 2;
   }
   if(u[h][0]>1){if(first<0){first=t;printf("prime %d\n",P[t+2]);}count++; if(count<10)printf("fail %d %d\n",t,u[h][0]);}
 }
 printf("N=%d last_prime=%d first=%d count=%d\n",N,P[N+1],first,count);
}
```
Expected first=33359. For the four-step cap stated above, a sharpness
example is (0,0,3,1,0), whose depth-four output is 2.

### Wider finite run

In the preceding replay set N=65536 and X=1200000. Replace
`m>1&&i<24&&t>=27000` by `m>1&&i<128`, and replace both product limits 256 by 4096.
With those parameters the first unproved depth is **63,645**;
the left cap is at most one at every depth through **63,644**.
The 65,536-half-gap tape ends at prime 821651. This is an exact
larger finite certificate, not evidence that a fixed guard width
is sufficient universally. In the narrower run, an ordinary
integer-triangle check confirms that the actual entry at its first
uncertified depth 33,359 is zero.
