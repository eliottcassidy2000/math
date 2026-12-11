# Fibonacci lines escape two-pair Pollock charts at prime centers

December 11, 2026 · Cauchy. This is an exact integer construction after the [first-escape family](cauchy_pollock_exact_escape_radius_unique_five_20261211.md), not an unrestricted proof of [Pollock's five-tetrahedron conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

**Claim.** Every sufficiently large [X,2X] contains ≫ X^(1/3)/log X targets N with five distinct positive tetrahedral summands at index radius ≤C√m about an odd prime center m, for any fixed C with 3/√26<C<1/√2. No representation in that radius has total index sum 5m. Moreover **no** representation in that radius consists of two reflected pairs about any common center, even a half-integer center different from m, and a fifth singleton. The target can be selected explicitly from m; the relative-density-one assertion for prime centers uses the known off-line Clebsch bound.

## 1. Integral affine lines through paired directions at infinity

Work with signed offsets r_i, s=Σr_i, A=Σr_i², B=Σr_i³ and T(u)=(u³−u)/6. For the s=B=−1 chart, appending a sixth coordinate 1 yields the [Segre cubic](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/segre15.pdf#page=3). The 15 matching planes pair the six coordinates into opposite pairs; in this affine chart they are exactly the two-pairs-plus-−1 configurations. Compare [Lagrange's Segre/Bring density calculation](lagrange_pollock_three_critical_rays_segre_bring_densities_20261210.md), which concerns local counts rather than these integer lines escaping the planes.

Classify integral affine lines r=b+t a in this chart when the primitive direction at infinity is a=(-u,-v,0,v,u), u≥v≥0. For u>v>0, put S=u²−v² and take u,v coprime. The coefficients of t²,t in the cube identity give Σa_i²b_i=Σa_i b_i²=0. Set s₁=b₁+b₅, s₂=b₂+b₄, t₁=b₅−b₁, t₂=b₄−b₂. The first relation gives s₁=v²W, s₂=−u²W for an integer W. If W=0 the line is paired. Otherwise the second relation is v t₁=u t₂, so t₁=uZ,t₂=vZ for an integer Z. Translate the line parameter by Z/2 to center both pairs. The new offset vector is

    b*=(v²λ,−u²λ,−1+2Sλ,−u²λ,v²λ),   λ=W/2.

The remaining cubic equation is exactly

    6Sλ[(1−Sλ)²−u²v²λ²]=0.

Thus a nonpaired line requires W=2/(S±uv) integral. Both denominators are odd for a primitive pair; the plus sign has denominator >1. The exact condition is therefore δ=u²−uv−v²=±1, and λ=δ. Now W is even, so t₁,t₂ are even by integrality, and the translation Z/2 is itself integral. Conversely these formulas always give a line, and the lone constant coordinate −1+2Sδ is not −1, so the line is not in any of the matching planes. The equal-slope primitive case u=v=1 pairs by regrouping opposite slope coordinates (t₁=t₂ if W≠0); with v=0 the moving pair is opposite and the three constant coordinates of sum and cubic sum −1 include −1 and one opposite pair. For the latter fact, the monic cubic with those three roots vanishes at −1 by Newton's identity.

The integer solutions δ=±1 with u>v≥1 are exactly consecutive Fibonacci pairs, starting with (2,1). Apart from that base, u<2v: u≥2v would give δ≥v², with equality only at 2v, ruling it out for v>1. For v=1 the only u>1 solving either equation is u=2. The descent (u,v)→(v,u−v) changes δ to −δ and strictly reduces the larger coordinate; its inverse is the Fibonacci step. This is a precise dynamics-to-geometry dictionary: the Pell norm gives the allowed *integral* marked lines, and the step changes the actual slope, not just a projected sign. No classification is asserted for nonpaired directions at infinity.

## 2. An integer escape on almost every prime center in a fixed progression

Take (u,v)=(3,2), δ=−1. The actual offsets and norm are

    r=(-4−3t, 9−2t, −11, 9+2t, −4+3t),
    Q(t)=(A−1)/2=13t²+157,  s=B=−1.
    Σ T(m+r_i) = 5T(m)+m[Q(t)−(m−1)/2]  for odd m.

Let M₀=32·121·3·7·19·23·47, and take m prime congruent to 199 modulo 2M₀; this is an invertible class. Choose the least positive t≡2 mod M₀ such that Q(t)>(m−1)/2, and set d=Q(t)−(m−1)/2. Then d>0 and d=O_M₀(√m), while d≡110 mod M₀. Indeed Q(2)=209, and (199−1)/2=99. In particular Q(t)≡209 mod121, so v₁₁(Q(t))=1. The integer identity above gives the desired N=5T(m)+md. As m increases, t∼√(m/26), and the positive, eventually distinct indices have radius 3t+4=(3/√26+o(1))√m<(3/5)√m.

If any positive witness has s=0, the [short Clebsch shell theorem](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) applies for large m since d=O(√m), forcing Q=d on the Clebsch cone. There is no line witness: v₁₁(d)=1, so d is not a sum of two squares. On a dyadic center scale [Y,2Y], each selected t accounts for a block of centers, with d running injectively and d=O(√Y). The number of d with off-line witnesses in each block is O_ε((√Y)^(2/3+ε)) by that theorem. There are O(√Y) blocks; thus at most O_ε(Y^(5/6+ε)) centers fail this exclusion. Meanwhile the prime number theorem for arithmetic progressions gives ≫Y/log Y prime centers in the fixed invertible class in any fixed-proportion interior interval. Therefore a relative-density-one subset of these primes has no fixed-sum representation, although the d progression is everywhere locally soluble in that chart.

## 3. Neither moving the pair center nor allowing half-integers repairs the two-pair model

For a competing witness with radius R≤C√m with C<1/√2, the identity 6md=(3m²−1)s+3mA+B excludes s≥1 by nonnegativity of the nonlinear remainder. To exclude s≤−2, increase integer offsets within the box until s=−2; this only increases the tetrahedral sum. At sum −2 the quadratic maximum in the real box of radius W=⌊R⌋ is 4W²+4 for W>2: an extreme point has four endpoints, which must balance because the last coordinate lies inside [−W,W]. Thus the residual is at most −m²+2mR²+O(m^(3/2)), which is negative. After excluding s=0 as above, necessarily s=−1.

If two pairs share any common center, write their offsets relative to m as h±a,h±b, with singleton offset −1−4h. Twice h is an integer, as are twice a and twice b, and all three doubled numbers have the same parity. Put H=a²+b². Exact expansion gives

    A = 2H+20h²+8h+1,
    B+1 = 6h K,    K=H−10h²−8h−2 ∈ Z.

Here K is integral even in the half-integer case by cancellation of the two half-integer parts. The target identity gives B+1≡0 mod 3m, hence m divides (2h)K. If h=0, the norm condition is H=Q(t), impossible by its odd 11-adic valuation. If h≠0, the singleton condition gives |h|≤(R+1)/4, so the prime m cannot divide 2h and must divide K. But B=O(m^(3/2)) gives A=m+O(√m); then

    K=m/2−20h²+O(√m).

Since R≤C√m and |h|≤(R+1)/4, this gives −m<K<m for all large m, so the only remaining possibility is K=0. That makes B=−1 and A=m+2d=2Q(t)+1. But K=0 also forces A=40h²+24h+5=10k²+12k+5 for k=2h. Modulo 11 we have Q(t)≡0, so k²−k−4≡0. Its discriminant 17≡6 is nonsquare modulo 11. This excludes the entire common-center reflected-pair model within the radius, not just the one centered at m.

Finally different m give different N for large m: the O(m^(3/2)) shells are separated by Θ(m²). Choose the center range inside the leading relation N∼(5/6)m³ to ensure [X,2X]. The prime-center count gives the claimed number of exact targets. No statement is made about pairs at two separate centers, or about Pollock targets outside the constructed family.

Archive draws: [March S67f Cassini as a norm identity](https://github.com/eliottcassidy2000/math/commit/9904620682b7ce6fa5ab89ee56baf7430292952a) suggested reading the allowed slope denominator as a unit condition; [August transverse prime-fiber descent](https://github.com/eliottcassidy2000/math/commit/46774bfd8cf1ba411c9fc4a5d9afdbc1fc1dcf1d) suggested excluding the zero-lift residue separately and keeping a prime factor to force an actual transverse gap; [October coordinate-pair cubic fibrations](https://github.com/eliottcassidy2000/math/commit/7f03d06bb820e2b580dfd8008490fec62e91407d) suggested splitting the invariant pair sums from within-pair differences, which gives the two linear relations on the affine line. These are proof ideas, not imported theorems about the Segre slice.

## Exact replay

```js
const sum=a=>a.reduce((x,y)=>x+y,0n), T=u=>(u**3n-u)/6n, M=32n*121n*3n*7n*19n*23n*47n;
function gcd(a,b){return b===0n?a:gcd(b,a%b)}
const mod=(a,p)=>(a%p+p)%p;
if(gcd(199n,2n*M)!==1n)throw Error("prime residue");
const slope=[];let u=2n,v=1n;
for(let j=0;j<40;j++){
 const delta=u*u-u*v-v*v,S=u*u-v*v,dir=[-u,-v,0n,v,u], b=[delta*v*v,-delta*u*u,-1n+2n*S*delta,-delta*u*u,delta*v*v];
 if(delta*delta!==1n||gcd(u,v)!==1n||b[2]===-1n)throw Error("Pell line");
 for(let t=-9n;t<=9n;t++){
  const r=b.map((z,i)=>z+t*dir[i]);
  if(sum(r)!==-1n||sum(r.map(z=>z**3n))!==-1n)throw Error("affine cubic");
 }
 slope.push([u,v]);[u,v]=[u+v,u];
}
for(let u=2n;u<=150n;u++)for(let v=1n;v<u;v++)if(gcd(u,v)===1n){
 const S=u*u-v*v,P=u*v;
 for(const w of [S-P,S+P])if(w!==0n&&2n%w===0n&&!slope.some(([a,b])=>a===u&&b===v))throw Error("denominator classification");
}
if(Array.from({length:11},(_,k)=>mod(BigInt(k*k-k-4),11n)).includes(0n))throw Error("K=0 modulo 11");
let targets=0, shifted=0;
for(let j=1n;j<=50n;j++){
 const t=2n+j*M,Q=13n*t*t+157n,r=[-4n-3n*t,9n-2n*t,-11n,9n+2n*t,-4n+3n*t];
 if(Q%11n||Q%121n===0n)throw Error("inert valuation");
 for(const d of [110n,110n+M,110n+2n*M]){
  const m=2n*(Q-d)+1n;
  if(mod(m,2n*M)!==199n||new Set(r).size!==5||m+r[0]<=0n||sum(r.map(x=>T(m+x)))!==5n*T(m)+m*d)throw Error("target");
  if(r.some(x=>25n*x*x>9n*m))throw Error("radius");
  targets++;
 }
}
for(let k=-15n;k<=15n;k++)for(let a=mod(k,2n);a<=15n;a+=2n)for(let b=mod(k,2n);b<=15n;b+=2n){
 const r=[(k-a)/2n,(k+a)/2n,(k-b)/2n,(k+b)/2n,-1n-2n*k];
 const K4=a*a+b*b-10n*k*k-16n*k-8n;
 if(K4%4n||4n*(sum(r.map(z=>z**3n))+1n)!==3n*k*K4)throw Error("moved center");
 shifted++;
}
console.log({pellLines:slope.length,targets,shifted});
```
