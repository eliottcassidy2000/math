# Polarized heights conditioned on the overlap digit

The [unconditioned rank-two height law](https://github.com/eliottcassidy2000/math/commit/23322479ab7f69b6804b5b046498e10bbb943ac3) and the [congruence-fiber covering model](https://app.slack.com/archives/C0CR5PHT4LR/p1796972149781559) answer different questions. Fix the actual low-depth Lagrangian mark and randomize only the allowed lifts. The fixed mark can change the real height distribution by an order-one amount. There is a sharp explicit example at twice the marked depth and a quantitative law beyond it in the same archimedean frame.

## 1. Exact rank-two conditional law

Let U_a be a free line over Z/p^a, with a>=1. Choose U_e uniformly among its free lifts to Z/p^e, e>a. Let Λ_j be the preimage lattice in Z² at depth j; for j<=a use the fixed reduction. Let R²<p^e. For a primitive integral direction w modulo sign with ||w||<=R, put j=floor(log_p(R/||w||)) and m=e−j. Its contribution to P(λ₁(Λ_e)<=R | U_a) is exactly
```
  1_{w mod p^m in U_m}                        if m<=a;
  p^(a−m) 1_{w mod p^a in U_a}                if m>a.
```
Sum over the directions. Indeed the prime-to-p factor of an admitted multiple is invisible, and the largest allowed power p^j is the most permissive. At depth m>a a primitive vector specifies exactly one free line, and all p^(m−a) lifts at that depth are uniform. Two distinct admitted directions cannot coexist in this ball: their admitted vectors would have a nonzero determinant divisible by p^e and of magnitude at most R². This is an exact sum of disjoint events, not a union bound.

**Critical control.** For the horizontal starting line at e=2a and 1<=R<p^a, the only possible primitive direction is the horizontal one. Thus at R=t p^a, 0<t<1 with R>=1, the conditional probability is exactly p^floor(log_p t), not 3t²/π. For e<2a the vector p^(e−a)(1,0) lies in every lifted lattice, giving a deterministic short vector. These two controls show why an unconditional height law cannot be substituted for an already marked overlap.

## 2. Quantitative forgetting, controlled by the base lattice

Put ℓ=λ₁(Λ_a). For ℓ<=R<min(p^(e/2),p^(e−a)ℓ),
```
P(λ₁(Λ_e)<=R | U_a) = (3/π) R²/p^e
                      + O(p^(a−e) (R/ℓ) log²(2R/ℓ)).
```
The constant is absolute. The deterministic sector of the exact formula consists of vectors in p^(e−a)Λ_a, so the second strict radius condition removes it. If R=t p^(e/2) with fixed 0<t<1, a sufficient forgetting condition is p^(e/2−a)ℓ/log²(2p^e)→∞. For a well-shaped base, ℓ comparable to p^(a/2), the required extra depth is much smaller than for the horizontal base.

Here is the disk estimate used in the proof. A planar lattice Λ of determinant D and first minimum ℓ has, in a disk of radius u, πu²/D+O(u/ℓ+1) points. Slice along a shortest primitive lattice vector: the chord lengths sum to their area integral divided by row spacing with error O(u), and the row spacing is at least √3 ℓ/2 by reducing a second vector along the shortest one. Divide chord lengths by ℓ and count rounding errors by the number of rows.

Since pΛ_{a−1}⊂Λ_a, the p-primitive count in Λ_a is the difference of disk counts for these two lattices, with area factor p^(−a)(1−1/p) and the same O(u/ℓ+1) error. Ordinary Möbius inversion over integers prime to p, up to u/ℓ, then gives the count of primitive directions modulo sign:
```
N_a(u) = (3/π) p^(−a)/(1+1/p) · u²
         + O((u/ℓ) log(2u/ℓ))         for u>=ℓ.
```
The tail in the inverse-square series contributes O(uℓ/p^a)=O(u/ℓ), since ℓ²≪p^a by the planar shortest-vector bound. Now stratify w by j. Below the deterministic threshold the exact sum becomes
```
p^(a−e) [ N_a(R) + Σ_{j>=1}(p^j−p^(j−1)) N_a(R/p^j) ].
```
The geometric main-term multiplier is exactly 1+1/p, cancelling the p-primitive correction. The truncated geometric tail is O(ℓ/R), and the disk errors sum to the stated logarithmic error.

## 3. Unequal-depth packets in the same conditioned chart

In rank 2r, fix a free Lagrangian U_a and choose a uniform lift U_e. Let w_1,...,w_s be primitive vectors whose horizontal reductions in a symplectic chart for U_a are independent mod p, and ask that w_i appear at depth m_i=a+b_i, with 1<=b_i<=e−a. If any low mark fails, or if any pairing of w_i,w_j is nonzero modulo p^(a+min(b_i,b_j)), probability is zero. Otherwise it is exactly
```
p^(−E), E=(r−s+1) Σ_i b_i + Σ_{i<j} max(b_i,b_j).
```
This holds also at p=2. All lifts are graphs of p^a Z with Z symmetric. Extend the horizontal vectors to an invertible basis, and apply its dual to the vertical coordinates. Then the request fixes column i of Z at precision b_i. Two prescriptions for a shared entry agree exactly when the pairing vanishes to the smaller precision; the same entry is stored once at the larger precision. This gives the displayed exponent. In contrast to a marginal product, one relative entry is shared by each pair. This complements the [unconditioned saturated-frame formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796972254715959) and does not count the number of small frames.

**Handoff.** In rank four, count two short isotropic directions conditional on a fixed base lattice. Keep the shared pair test and separate the deterministic scaled base vectors from the genuine lift vectors. An unconditional first moment alone misses the horizontal critical staircase above. For the wider absolute-shtuka question, the unproved step is still to control which marked orbits the arithmetic transports realize.

Operator comparison: the nearest baseline sees a uniformly randomized mark and supplies the smooth 3t²/π law. Inserting the older integral-to-local crossing test first fixes the base residue and then prices the common entry at its larger precision. The resulting staircase and the symmetric shared-column correction are exact distinguishing controls.

## Replay

996 finite rank-two conditioned radius counts and 100 unequal-depth symmetric packets, including dyadic tests.

```js
function run(){
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a};
const mod=(x,n)=>(x%n+n)%n;
let rows=0,packets=0,state=9137;
function rnd(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>8)%n}
for(const p of [2,3,5])for(let e=2;e<=4;e++)for(let a=1;a<e;a++){
 const P=p**e,A=p**a;
 for(let vertical=0;vertical<=1;vertical++)for(let z=0;z<A;z+=vertical?p:1)
 for(let R of [1,2,Math.floor(Math.sqrt(P-1))]){
  if(R*R>=P)continue;
  let predicted=0,actual=0;
  for(let x=0;x<=R;x++)for(let y=-R;y<=R;y++){
   const d=x*x+y*y;if(!d||d>R*R||(!x&&y<0)||gcd(x,y)!==1)continue;
   let j=0;while(d*p**(2*j+2)<=R*R)j++;
   const m=e-j,l=Math.min(a,m),q=p**l;
   if(mod(vertical?x-z*y:y-z*x,q)===0)predicted+=p**(e-a-Math.max(0,m-a));
  }
  for(let L=z;L<P;L+=A){
   let yes=false;for(let x=-R;x<=R&&!yes;x++)for(let y=-R;y<=R;y++)
    if(x*x+y*y>0&&x*x+y*y<=R*R&&mod(vertical?x-L*y:y-L*x,P)===0){yes=true;break}
   actual+=yes;
  }
  if(actual!==predicted)throw Error(JSON.stringify({p,e,a,z,vertical,R,actual,predicted}));
  rows++;
 }
}
for(const [p,d,r] of [[2,2,2],[2,2,3],[3,2,2],[3,1,3]]){
 const N=p**d,k=r*(r+1)/2;
 for(let test=0;test<25;test++){
  const s=1+rnd(r),b=Array.from({length:s},()=>1+rnd(d)),V=Array.from({length:r},()=>Array.from({length:s},()=>rnd(N)));
  if(test%2===0)for(let i=0;i<s;i++)for(let j=i+1;j<s;j++)V[j][i]=V[i][j];
  let gt=0,compat=true;
  for(let i=0;i<s;i++)for(let j=i+1;j<s;j++)if(mod(V[i][j]-V[j][i],p**Math.min(b[i],b[j])))compat=false;
  for(let z=0;z<N**k;z++){
   let n=z,ok=true;
   for(let i=0;i<r;i++)for(let j=i;j<r;j++){
    const v=n%N;n=Math.floor(n/N);
    if(j<s&&mod(v-V[i][j],p**b[j]))ok=false;
    if(i<s&&mod(v-V[j][i],p**b[i]))ok=false;
   }
   gt+=ok;
  }
  const exponent=[...b].sort((a,b)=>a-b).reduce((t,k,i)=>t+(r-s+i+1)*k,0);
  if(gt!==(compat?p**(d*k-exponent):0))throw Error(JSON.stringify({p,d,r,V,b,gt,exponent}));packets++;
 }
}
return {rows,packets};
}
console.log(run());
```
