# The exact leading cubic interval for two separated frozen slabs

Complement [Hadamard's minimum-flip construction](https://github.com/eliottcassidy2000/math/blob/a7f8d94a679eb49943a77057eb3afa2eb95e1215/research/gilbreath-joint-slab-exact-cubic-jet-saving.md), [Euler's all-degree consecutive-band construction](https://github.com/eliottcassidy2000/math/blob/3aca9648de0b7f5b54403010905b2369c4df416c/research/gilbreath-two-slab-all-degree-capacity-and-disjoint-pitch.md), and the [sharp quadratic scale](https://github.com/eliottcassidy2000/math/blob/39fc14a4d8fb93d5b6eae0801e8cb9ab1f27e43/research/gilbreath-two-slabs-quadratic-interval-sharp-scale.md). Keep the selected count in each length-L slab fixed, and keep the joint first and second binomial moments fixed.

**Theorem.** When L≪D≪L⁴, the largest attainable contiguous interval of cubic binomial moments has span
```
(1/32 + o(1)) D L³.
```
This leading constant also bounds the total range even if holes are allowed. When D≫L⁴ no contiguous interval can have span exceeding O(L⁴), though the total range can be much larger. There is an elementary finite construction, separate from the asymptotic one: two length-1024 slabs at distance 100000 give a contiguous cubic span of **336,632,701,150**, preserving all three lower readings (the two quotas plus first and second moments). Frozen signs only.

## Cubic upper bound: flatten the derivative at both centers

Let u=j−(L−1)/2 in each slab, and set t=u in the lower slab and t=D+u in the upper. Subtract global degree-≤2 terms from the observed cubic to use p(t)=t³/6−D t²/4. This has the same leading coefficient as binom(t,3), and any global translation of the variable changes only lower terms. Its derivative is t(t−D)/2. Subtract its value at each slab center independently, which is permitted because the two quotas are fixed. The residual cubic observable is
```
D/4 (Σ_upper u² − Σ_lower u²) + (Σ_all u³)/6.
```
For any fixed quota q, the largest difference in Σu² is between the q largest and q smallest squares in the slab. The difference is maximized at half quota (up to rounding): its successive increment is the next upper square minus the next lower square, nonnegative before half and nonpositive afterward. Its value is L³/16+O(L²), by summing the outer and inner halves. Thus the first term has span at most D L³/32+O(D L²), while the second has span O(L⁴). This proves the upper constant.

For fixed quotas, variation of the first term lies in the D/4 lattice: the fractional part of u² is the same for all the slots of a given slab. Therefore when D≫L⁴, the bands given by the cubic local residual have genuine gaps separating them. In particular their combined contiguous span cannot exceed that local O(L⁴) bound.

The same flattening gives the general fractional upper order O_r(D^floor(r/2) L^(ceil(r/2)+1)) at degree r for D≥L, by using a polynomial whose derivative has a zero of multiplicity floor((r−1)/2) at one center and ceil((r−1)/2) at the other. This does not assert a matching higher-degree leading constant.

## Sharp coarse coefficient, then fill every residue

Take an interior aligned tail of length M divisible by four in both slabs. On one tail of length M, consider half-quota selections symmetric in the center, with the inner half or the outer half selected. Their first moments are identical; their quadratic binomial moments differ by M³/32+O(M²). The center of the full Newton zonotope has the same count and first moment. Contracting this segment toward the center preserves those lower targets. By [Gauss's exact interior saturation](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md) every integer quadratic value in the contracted segment is attained by distinct slots, losing only O(M² log M) from its span. Choose this subset in the upper tail and its complement in the lower one. By the binomial translation formula the total quadratic moment stays fixed, and the cubic difference between choices is D times the varying native quadratic moment. Thus the entire sharp-scale coarse progression is exact.

For the fine bank, there is a useful elementary recursion. If an n-slot family fixes all grades below k and contains a contiguous grade-k interval of span T≥n, two independently translated complementary copies give grade-(k+1) progressions of step n and n+1. Put the pair of step n in the first 2n slots and the pair of step n+1 in the next 2n+1 slots. They are disjoint. Their combined values n a+(n+1)b, 0≤a,b≤T, contain a consecutive band of span 2n(T−n)+T by the [adjacent-steps calculation](https://github.com/eliottcassidy2000/math/blob/39fc14a4d8fb93d5b6eae0801e8cb9ab1f27e43/research/gilbreath-two-slabs-quadratic-interval-sharp-scale.md). Every lower moment remains fixed: the common higher local moment cancels between complement copies, and the translation contributes only d times the one free lower moment.

Start at k=1 with fixed-quota subset sums on n slots, of span floor(n²/4). Two recursion steps give a native cubic band of span Θ(n⁴) using 16n+5 slots. Thus O(D^(1/4)) slots suffice to fill the entire coarse pitch. Place this bank in the first slab's initial slots, then start both coarse tails after its end. Since D≪L⁴ the reserve is o(L), so M=(1−o(1))L and the lower construction attains the upper constant. No repeated slot is introduced.

## Fully elementary concrete bank

The following certificate uses the recursion for *both* banks, not the asymptotic saturation theorem. Native cubic span 201150 on 261 slots fills the 100000 pitch. Native quadratic span 3366325 on 761 slots provides the coarse progression. Their supports are disjoint; the summed interval has the displayed span. The replay checks exact moments and location bounds at the endpoints and pitch boundaries; the interval proof gives all intermediate values.

```js
function base(n){
 const q=n>>1;
 return {n,T:q*(n-q),pick(d){
  const u=Math.floor(d/q),v=d%q;
  return Array.from({length:q},(_,i)=>i+u+(i>=q-v?1:0));
 }};
}
function pair(F,a,b,t){
 const x=new Set(F.pick(t)),out=[];
 for(let i=0;i<F.n;i++)out.push((x.has(i)?b:a)+i);
 return out;
}
function next(H){
 const n=H.n,T=H.T;
 if(T<n)throw Error("short input");
 const W=2*n*(T-n)+T;
 return {n:4*n+1,T:W,pick(z){
  const w=n*n+z;
  for(let t=n;t<=2*T-n;t++){
   const b=w-n*t;
   if(b>=Math.max(0,t-T)&&b<=Math.min(T,t))
    return [...pair(H,0,n,t-b),...pair(H,2*n,3*n+1,b)];
  }
  throw Error("fine repair");
 }};
}
const F=next(next(base(16))),G=next(base(190)),L=1024,D=100000;
const span=D*G.T+F.T;
function both(t){
 const k=Math.min(G.T,Math.floor(t/D)),u=t-k*D;
 const W=[...F.pick(u),...pair(G,F.n,F.n+D,k)];
 if(new Set(W).size!==W.length||W.some(i=>i<0||!(i<L||i>=D&&i<D+L)))throw Error("slot");
 const m=Array(5).fill(0n);
 for(const q of W){
  const i=BigInt(q);m[+(q>=D)]++;m[2]+=i;m[3]+=i*(i-1n)/2n;m[4]+=i*(i-1n)*(i-2n)/6n;
 }
 return m;
}
if(F.n!==261||F.T!==201150||G.n!==761||G.T!==3366325||span!==336632701150)throw Error("constants");
const s=both(0);
for(let t of [0,1,99999,100000,100001,span-201151,span-201150,span-1,span]){
 const q=both(t);if(q.slice(0,4).join()!==s.slice(0,4).join()||q[4]-s[4]!==BigInt(t))throw Error("moments");
}
```

**Archive transfers.** The [marked two-terminal profile](https://github.com/eliottcassidy2000/math/blob/8db86f08733ddbda9165fcf2b4b3081e7f859986/research/colliding-gain-theta-exact-terminal-profile.md) composes the full fiber rather than its extremal count, matching the sum of two adjacent-pitch intervals here. The [Ferrers guarded slots](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) preserve an address through recursive insertion; the spare slot between the two complementary pairs keeps the radix recursion physically disjoint. [Ternary Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separate a local congruence mechanism from actual realization: the fine cubic bank supplies all residues with physical distinct slots, not merely a congruence calculation.
