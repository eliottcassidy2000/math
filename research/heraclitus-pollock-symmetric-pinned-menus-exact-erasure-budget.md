# Symmetric pinned Pollock menus have a sharp arbitrary-erasure budget

[Weil's three-chart theorem](https://github.com/eliottcassidy2000/math/blob/3906a87b6be565068ae9b112d83961557e7cea9f/research/weil-pollock-three-pinned-charts-sharp-local-menu.md) permits the chart to be selected after seeing the prime and target. The following is a robust version: to withstand any e charts being removed, the exact minimum is e+3 for all sufficiently large primes. There is a single explicit family, with linear center height, and its double failures have an exact census.

## Symmetric charts and the cubic test

Use the standard centered tetrahedral polynomial F(x)=(x³−x)/6, with zero total index sum. For shape (−a,0,a), let W be half the second index moment and N the tetrahedral target. Square coordinates U,V,Z obey
    U+V+Z = W−2a²,   a(Z−U)=N.
Changing back to the usual positive-index polynomial is a common translation, not a height theorem. To prescribe any first moment S locally, translate every index by S/6 (a unit denominator); this induces an invertible common shift of the other two target coordinates.

A prime is good for the shape when it admits a mod-p solution with at least two nonzero offsets. The corresponding two derivative columns are independent, so this is a sufficient test for every lift of the target and the quadratic moment. For p≥29 and p not dividing 2a:

* Off the three lines N=0 and N=±a(W−2a²), the three affine coordinate roots are distinct. The character-sum estimate in [Littlewood's pinned-chart proof](https://github.com/eliottcassidy2000/math/blob/74ffa1d794691d9c907e1a71dc279880d7f07813/research/littlewood-pollock-six-slot-pinned-centres-squareclass-gluing.md) supplies three nonzero squares.
* On N=0 off the other two lines, set U=Z to a nonzero square. The remaining equation v²+2u²=W−2a² has at least p−1 solutions for its nonzero right-hand side, with at most two at u=0. This follows from the norm count in the nonsplit case and the product of two distinct linear forms in the split case. The middle line is therefore harmless there.
* When −2 is a square, Littlewood's two split tests hold (normalized r=2) so the chart is good everywhere. When −2 is nonsquare, every point on either extreme line lacks a regular solution: subtract that line and the binary form is ±a times v²+2w², up to renaming. This also shows that at exact p-adic valuation one of this difference, no lift exists.

Take m=e+3 shapes with a=1,3,…,2m−1, and p≥29 with p>6m−3. A given target lies on the extreme line for signed d iff d is a root of
    2d³ − Wd + N = 0.
The 2m signed candidates are distinct mod p. Three roots in this bank would have sum 0 mod p by the missing square coefficient. But the integer sum of three signed odd numbers is odd, nonzero, and has absolute value ≤6m−3<p. Thus at most two charts can be bad, and at least one still works after any e deletions. This avoids a cubic number of generic concurrency checks. It is the local counterpart of [heterogeneous Petersen drawing frames](https://github.com/eliottcassidy2000/abstract-structures/blob/6a6ac5823c96496e9a26c03b2e929b83e67a6dc8/abstract-concepts/petersen-exact-sixteen-integral-repair-frames.md): keep the demand fixed and vary the frame, without assuming one frame serves all demands at once.

For sharpness, any menu of at most e+2 leaves at most two surviving charts when e are removed (or none if the entire menu can be removed). Pick nonparallel extreme lines from the two survivors. Their anisotropy squareclasses are negative rationals, so there are infinitely many arbitrarily large primes making both nonsquares (the single progression −1 modulo their common quadratic conductor, with finite exclusions). At the intersection modulo such a prime, choose a lift of N avoiding the at most two forbidden residues modulo p². Both residual binary forms then demand valuation one, which they cannot realize. The identical one-chart argument handles a sole survivor. This quantifies over the fixed rational menu and does not require the target to be fixed in advance.

## Exact register census

At nonsplit primes in the stated range, exactly 4 binom(m,2)=2m(m−1) residue targets (W,N) are bad in two charts. Each pair of charts supplies four distinct extreme-line intersections, and no three extreme lines meet. The two lines in a single chart intersect once and their chart contributes 2p−1 bad points. Hence exactly 2mp−4m²+3m targets are bad in one chart, and all others in none. In the split class there are no bad targets. At each two-chart intersection exactly (p−1)² of its p² lifts of (W,N) modulo p² have both line differences of valuation one: the two forbidden N-lifts agree at exactly one W-lift because the slopes are distinct. This counts that specific obstruction, not all possible p-adic failures or a height bound for positive integers. Nothing here proves six-slot global coverage, five tetrahedra, or seven octahedra.

## Exact replay

The finite replay checks 770,628 shape-target incidences and 25 double-intersection lift grids. The proofs above give the unbounded statements.

```js
const mod=(x,p)=>(x%p+p)%p;
let checked=0, liftChecks=0;
for(const m of [3,4,5,6,9,12]) for(const p of [29,31,37,41,43,47,53,59,73,79]) {
 if(p<=6*m-3)continue;
 const sq=[...new Set(Array.from({length:p},(_,j)=>j*j%p))],split=sq.includes(p-2);
 const fail=new Uint8Array(p*p);
 for(let a=1;a<2*m;a+=2){
  const seen=new Uint8Array(p*p);
  for(const U of sq)for(const V of sq)for(const Z of sq){
   if((U>0)+(V>0)+(Z>0)<2)continue;
   seen[p*mod(2*a*a+U+V+Z,p)+mod(a*(Z-U),p)]=1;
  }
  for(let W=0;W<p;W++)for(let N=0;N<p;N++) {
   const pred=!split&&[a,-a].some(d=>mod(N-d*(W-2*d*d),p)===0);
   if(!seen[p*W+N]!==pred)throw Error(JSON.stringify({p,m,a,W,N}));
   if(pred)fail[p*W+N]++;
   checked++;
  }
 }
 const hist=[0,0,0]; for(const n of fail) { if(n>2)throw Error("three"); hist[n]++; }
 if(hist[2]!==(!split?2*m*(m-1):0)||hist[1]!==(!split?2*m*p-4*m*m+3*m:0))throw Error("hist");
 if(!split){
  const P=p*p;
  const W=26,N=24;
  let c=0;
  for(let i=0;i<p;i++)for(let j=0;j<p;j++){
   const x=W+i*p,y=N+j*p;
   if([1,3].every(d=>mod(y-d*(x-2*d*d),P)!==0))c++;
  }
  if(c!==(p-1)**2)throw Error("lift");
  liftChecks++;
 }
}
console.log({checked,liftChecks});
```
