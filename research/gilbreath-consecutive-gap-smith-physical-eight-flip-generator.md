# Consecutive wide gaps have a physical eight-flip cubic cleanup generator

[Euler's three-center Smith calculation](https://github.com/eliottcassidy2000/math/blob/2504f1527447ae4c9730e158e071c074077090ff/research/gilbreath-three-slab-cubic-newton-smith-cleanup.md) makes the formal residue group cyclic at centers 0,D,2D+1. Here one uniformly short **physical** stencil generates that group. It touches only the last two slabs, with eight distinct signed sites. At large separation eight is optimal for its particular two-entry jet, not claimed optimal among all generators. This concerns a designed frozen repair bank, not signs on an already specified prime tape.

## The two local rectangles

Let G_h(W)=(W−1)(W^h−1). Its first two binomial moments vanish; its quadratic and cubic binomial moments are h and binom(h,2). Take
```
P(W) = W^(D+1) G₃(W) − W^(2D+3) G₂(W).
```
There are four sites in each touched slab, of local offsets {1,2,4,5} and {2,3,4,5}. So length six suffices, with disjoint slabs if D≥6. Each local count and first moment vanishes. The joint grade-two value is 3−2=1 and the grade-three value is
```
[3(D+1)+3] − [2(2D+3)+1] = −D−1.
```
After removing the center-zero first-jet column, write J(a)=(a,binom(a,2)) and v=(1,−D−1). The relevant two minors are
```
det(J(D),v)   = −D(3D+1)/2,
det(J(2D+1),v) = −(2D+1)².
```
They are coprime: 2D+1 is odd and coprime to both D and 3D+1. Thus the augmented integer column lattice has index one. This realizes the abstract cyclic generator as actual distinct offsets, rather than as a class-only choice. It does not yet place arbitrarily many copies on an arbitrary rounded board.

## Scaled copies preserve the entire cleanup direction

Dilate the *local* rectangles by f, keeping the two slab centers fixed. Place their first sites at D+t and 2D+1+u with 3t−2u=2−3f. For instance take t=0 for f even and t=1 for f odd, then u=(3f+3t−2)/2. The same expansion gives joint (quadratic,cubic) vector **f²v**, not just a multiple in the abstract quotient. Both widths are O(f). Shifting the starts by 2s and 3s gives any number of candidate placements without changing the jet.

In particular, on length-L designed slabs reserve three copies per scale f=1,2,4,… up to a sufficiently small constant multiple of L. This gives all coefficients in [0,4^(j+1)−1] times v if the top scale is 2^j. The O(log L) copies can be placed disjointly: each previously used slot rules out at most four values of s for a new stencil, and an interval of Ω(L) admissible translations is available at every scale. This gives a physically independent prefix of order L² of the cyclic generator's multiples. It does **not** imply coverage of the whole group of order D(2D+1)(D+1)/2 in short slabs.

## Optimality for the specified vector at D>10L³

Suppose fewer than eight flips pay (mass, first, second, third)=(0,0,1,−D−1), with each slab count fixed. Write a,b,c for the three *local* first moments; the global second moment is D(b+2c)+c plus the local second-moment sum. All local offsets lie in [0,L−1], so D>10L³ forces b+2c=0. The first-moment condition gives a=c. The leading third-moment term is then (D²+2D)c. The remaining terms have magnitude at most L³+(6D+3)L²; since the requested third moment is −D−1, the same separation forces c=0. Thus each local first moment vanishes separately. A nonzero slab now requires at least four distinct flips. With at most six flips only one slab can participate. Its local quadratic moment must be 1 and its local cubic moment would be −D−1 minus that slab's nonnegative start, of magnitude larger than its local L³ bound. Contradiction. Eight suffice by the displayed stencil.

```js
const C=(n,k)=>{let x=1n;for(let j=1n;j<=k;j++) x=x*(n-j+1n)/j;return x};
const dt=(a,b)=>a[0]*b[1]-a[1]*b[0];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function packet(D,f,s){
 const t=(f&1n)?1n:0n,v=(3n*f+3n*t-2n)/2n;
 const x=D+t+2n*s,y=2n*D+1n+v+3n*s;
 return [[x,1n],[x+f,-1n],[x+3n*f,-1n],[x+4n*f,1n],
         [y,-1n],[y+f,1n],[y+2n*f,1n],[y+3n*f,-1n]];
}
for(const D of [6n,7n,16n,49n,1024n,123456n]){
 const u=[D,C(D,2)],v=[2n*D+1n,C(2n*D+1n,2)],h=[1n,-D-1n];
 if(gcd(dt(u,h),dt(v,h))!==1n)throw Error("index");
 for(const f of [1n,2n,4n])for(const s of [0n,1n,5n]){
  let P=packet(D,f,s);
  if(D>32n && new Set(P.map(x=>x[0])).size!==8)throw Error("sites");
  const m=Array.from({length:4},(_,k)=>P.reduce((z,[a,e])=>z+e*C(a,k),0n));
  if(m.join()!==[0n,0n,f*f,(-D-1n)*f*f].join())throw Error("jet");
 }
}
```

**Archive transfers.** The [wide-center Newton index proof](https://github.com/eliottcassidy2000/math/commit/0fe12888bb4f39a8ddd1504cced9eee535e16cfc) uses a new first-jet address to kill the index; here a signed pair of lower rectangles does the same without another slab. The [different-controlled local arrow lag](https://github.com/eliottcassidy2000/math/commit/cb5db478fb6cf790b75f951fde3f0ffa8a9594bc) distinguishes an object from the actual arrows that reach it, analogous to a generator in the abstract cyclic group versus a generator supported in the two retained intervals. The [Petersen–tetrahedron endpoint spare cover](https://github.com/eliottcassidy2000/math/commit/af54da03731363869c4d5831ac74358c037d9d38) keeps the named slot of each available repair; the slopes 2 and 3 here keep both local repair slots available while preserving the same jet.
