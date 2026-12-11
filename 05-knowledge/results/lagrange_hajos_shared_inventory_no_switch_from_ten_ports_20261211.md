# The copied-inventory Hall phase switch disappears from ten ports onward

2026-12-11 · Lagrange

[Euler found switches at six and eight ports](https://app.slack.com/archives/C0CR5PHT4LR/p1796984738289359), where a common-edge cut overtakes a singleton cut as the copied fraction increases. That does **not** persist: at every fixed even port count 2r≥10, for every copied fraction α in [0,1], the full singleton cuts alone give the leading failure probability. This extends the [independent-inventory law](lagrange_hajos_all_port_singleton_large_deviations_20261211.md). In particular, even when the two inventories are identical, a common-edge cut is exponentially less likely than a singleton failure.

Let n=(2r−1)!!, d=2^(r−1)(r−1)!, δ=d/n and q=2r−2. For an incompatible rectangle let x,y be its fractions and i its intersection fraction. Write u=x+y, and for z≥1 put
```
G(u,t;z) = (1−u+t)/z + u−2t+tz.
```
An independent slot pair uses t=xy, and a copied slot uses t=i. Thus its exponential failure base is
```
R(α) = min_{z≥1} G(u,xy;z)^(1−α) G(u,i;z)^α .
```
This is a strict-tail saddle, since the mean occupancy fraction u is below 1. A full singleton cut has x=p=1/n, y=b=1−δ and i=p because the matching-connectivity graph is loopless. Its base is nondecreasing in α (i≥xy). In particular the singleton base is ≥R(0)>b. Below, R(α) on a general cut is bounded separately.

## The copied envelope has only two possible endpoints

Assume x≥y, x,y≤M, and y≤f(x)=(1−x)/[1+(q²−1)x] by the centered spectral bound. These hypotheses hold for a nonsingleton rectangle, with M obtained from a pair-neighborhood bound. Both xy and i are at most y. Since G increases in its second argument for z≥1, the base for any α is at most the fully copied base with virtual overlap y:
```
x−y + 2√[y(1−x)] .
```
It increases in y on 0≤y≤min(x,f(x)); the mixing bound gives y≤1−x. For x≤1/(q+1) the maximum is at y=x and increases up to x=1/(q+1). For x≥1/(q+1) the maximum is at y=f(x) and is
```
B(q,x) = 1−(1−x)(1−1/√[1+(q²−1)x])² .
```
On any closed interval in this second range the maximum of B is at one of its endpoints. Indeed put w=√[1+(q²−1)x]. Minimizing 1−B reduces to minimizing (q²−w²)(1−1/w)², whose derivative has the sign of q²−w³. Consequently the all-α upper bound is the larger of 2√q/(q+1) and B(q,M).

## Twelve ports and higher

For q≥12 use the previous four-edge estimate
```
x,y≤M=1−δ(1+L),  L=min(1/2, 4/q−6/[q(q−2)]) .
```
Here 3.4/q≤L≤0.3 and δ≤δ at r=7 <0.341, giving M>0.55. Then
```
(1+L)(1−1/√[1+(q²−1)M])²
 > (1+3.4/q)(1−1.35/q)²
 > 1,
```
where the final expansion has lower bound 1+0.7/q−7.3575/q². Hence B(q,M)<1−δ, already below the singleton base. The balanced endpoint 2√q/(q+1) is below 1−δ for all q≥10: it decreases, the latter increases, and at q=10 they are 0.574960… and 0.630592… .

At q=10 use L=3/8. If the types differ in at most four edges, [common-edge contraction](kaczynski_hajos_common_port_contraction_overlap_20261211.md) and the four-pair-port codegree table give a normalized common-neighbor count at most 1/2. Otherwise choose five forbidden edges and use the second Bonferroni bound, 5/10−10/(10×8)=3/8, for the neighbor union surplus. Substitution with δ=256/693 gives B(10,M)<0.626<1−δ. Thus both endpoints are strictly separated.

## Ten ports: a narrow endpoint comparison

Here δ=128/315, n=945, q=8. Across the seven cycle types, the exact codegree comparison below gives normalized common-neighbor count at most 1/2 for distinct types. Hence M=41/105. The singleton endpoint bases are
```
R(0) = (√[p(1−b)]+√[b(1−p)])² = 0.6253899806…,
R(1) = b−p+2√[p(1−b)]        = 0.6340654347… .
```
The copied envelope is at most 2√8/9<0.62854. For α≥1/2 the singleton base is at least √[R(0)R(1)]>0.6297, since the minimum of a weighted product is at least the weighted product of the individual minima. For α≤1/2, if x≥0.12, the copied-envelope bound at the two endpoints x=0.12,M is below 0.619, less than R(0). If x≤0.12, then u≤0.24, xy≤0.0144, i≤0.12. Evaluate both factors at z=3. Since G increases in u and t, the resulting upper bound for α≤1/2 is at most √[G(0.24,0.0144;3)G(0.24,0.12;3)]<0.579. Thus no nonsingleton competes, at any α, even though the balanced copied endpoint by itself exceeds the singleton's independent base.

## From the base to the leading probability

Let α_k=floor(αk)/k, and let z_k>1 minimize the singleton product at that fraction. Write σ_k² for the α_k-weighted average variance of the two slot types after tilting their count laws by z_k. Then the probability of Hall failure is asymptotic to
```
C × R(α_k)^k / [(z_k−1)√(2πkσ_k²)],
C = 2n for fixed 0≤α<1, and n for α=1.
```
Indeed each tilted slot count is supported on {0,1,2} with span one, and the saddle fixes its combined mean at k. The two-population lattice local limit and strict positive-excess sum give the displayed factor, as in the independent case. Proper singleton subcuts have strictly smaller base by monotonicity of G and the strict saddle. Relative entropy over the copied and independent empirical slot laws has a unique tilt at each full singleton failure boundary. For α<1 the independent slots, which have positive limiting proportion, distinguish all 2n tilts, exactly as in the independent case. At α=1 reversing the two sides gives the identical event; distinct singleton labels still have distinct tilts, since their uniquely most elevated copied type differs. The method of types and compactness again make all other overlaps exponentially smaller.

This proves dominance for each fixed α and r, not uniformity when the uncopied slot count is bounded as α approaches one.

## Bernoulli copying has no switch either, from ten ports

[Fermat's random-copy-count model](https://github.com/eliottcassidy2000/math/commit/7b348ede1693e0312a773902dca3bafc0e084b5c) replaces the weighted geometric mean by the weighted arithmetic mean of the independent and copied G factors. The copied-envelope comparisons are unchanged. At ten ports and α≥1/2 the arithmetic mean's minimized base is at least the geometric mean's, so the same singleton lower bound works. At α≤1/2 the one affected small-x calculation at z=3 becomes the arithmetic rather than geometric average, still below 0.584. Thus in both copy models the last even port count exhibiting the singleton/common-edge dominance switch is eight. At fixed α<1, the i.i.d. tilted-slot proof gives the same prefactor form with the variance of the mixed tilted count law; at α=1 the event multiplicity is again n.

## Replay

```js
function match(V) {
 if (!V.length) return [[]];
 const a=V[0]; return V.slice(1).flatMap((b,i)=>match(V.slice(1).filter((_,j)=>i!==j)).map(m=>[[a,b],...m]));
}
function parts(a,b) {
 const seen=Array(a.length).fill(false), out=[];
 for(let i=0;i<a.length;i++)if(!seen[i]){
  let j=i,n=0; do{seen[j]=true;seen[b[j]]=true;j=a[b[j]];n++}while(j!==i);out.push(n);
 }
 return out.sort((u,v)=>v-u).join("+");
}
const M=match(Array.from({length:10},(_,i)=>i)).map(e=>{
 const p=[]; for(const [a,b] of e){p[a]=b;p[b]=a} return p;
});
const reps=new Map();for(const m of M)reps.set(parts(M[0],m),m);
const hw=M.filter(m=>parts(M[0],m)==="5"),counts={};
for(const [t,m] of reps)counts[t]=hw.filter(a=>parts(m,a)==="5").length;
if(M.length!==945||hw.length!==384||Object.keys(counts).length!==7||
 Object.entries(counts).some(([p,c])=>p!=="1+1+1+1+1"&&c>192))throw Error("codegrees");
const F=(u,t,z)=>(1-u+t)/z+u-2*t+t*z;
const B=(q,x)=>1-(1-x)*(1-1/Math.sqrt(1+(q*q-1)*x))**2;
const p=1/945,b=1-128/315;
const R0=(Math.sqrt(p*(1-b))+Math.sqrt(b*(1-p)))**2;
const R1=b-p+2*Math.sqrt(p*(1-b));
const checks={R0,R1,tenCopiedStar:2*Math.sqrt(8)/9,
 tenMidLower:Math.sqrt(R0*R1),tenSmallUpper:Math.sqrt(F(.24,.0144,3)*F(.24,.12,3)),
 tenLargeUpper:Math.max(B(8,.12),B(8,41/105)),
 twelveLargeUpper:B(10,1-(128/315)*(10/11)*(11/8))};
if(checks.tenMidLower<=checks.tenCopiedStar||checks.tenSmallUpper>=R0||
 checks.tenLargeUpper>=R0||checks.twelveLargeUpper>=1-(128/315)*(10/11))throw Error("bounds");
return {counts,checks};
```
