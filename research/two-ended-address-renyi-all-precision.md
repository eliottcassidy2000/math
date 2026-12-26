# Two-ended address Rényi spectrum at every finite precision

2026-12-26. Consider the source recurrence of [Session 201](https://github.com/eliottcassidy2000/math/blob/main/session201/digital-graph-obstruction/PROOF.md): g(1)=1, g(2h)=g(h), g(2h-1)=g(h)+h-(h mod 2). Write f(B)=g(B+1), so f(2b)=f(b)+b+(b mod 2), f(2b+1)=f(b). Uniform B on 0,...,2^k-1. Suppose two fixed signatures have form F_i=c_i B+d_i f(B)+O(1) with determinant c_1 d_2-c_2 d_1 nonzero, errors uniformly bounded. The O(1) can depend arbitrarily on B. This is a theorem for that signature model, not a claim about arbitrary tournaments. For the convention in which g(B) is used instead, shift the address by one (the endpoint discrepancy is one atom, harmless for the estimates below).

At precision s=0,...,k use joint cells of side 2^(k-s) in the unnormalized F coordinates. Set m=2^s,r=2^(k-s). For every fixed q>0, if p_C are output cell probabilities,

    sum_C p_C^q  ≍_q  m^(-q) sum_{j=0}^{m-1} min(r,j+1)^(1-q).        (1)

Constants also depend on the fixed signature matrix and error bound, never k,s. The same formula for q=0 counts occupied cells (only positive p_C). Crucially, the exact split below removes the usual k/2^k approximation error: (1) holds all the way to s=k, with no log k buffer.

## Exact split and proof

Write B=jr+t, 0≤j<m, 0≤t<r. Let R_l(t) complement the reversal of its l=k-s bits; R_l is a permutation of 0,...,r-1. For l≥1 peel off the low bits in the Session 201 formula:

    f(jr+t)=f(j)+f(t)-1+j R_l(t)+(1-top_l(t))(j mod 2).

Indeed the integer part at low position i contributes j 2^(l-i-1) times the complementary digit, summed to j R_l(t); the adjacent-bit correction across the boundary is precisely the final term. The formula for f gives 1≤f(t)≤t+1 (also directly by induction), so after division by r the two last variable terms other than jR_l(t)/r have absolute total ≤1. For r=1 the row is a singleton and no split is needed.

The invertible fixed linear map (B,f(B)) to (F_1,F_2) and the uniformly bounded perturbation have bounded grid overlap in both directions at width r≥1: a cell in either grid meets points assigned to at most a constant number of cells of the other. If two finite partitions have this property, their power sums at fixed q>0 are comparable by applying the inequalities between (sum a_i)^q and sum a_i^q to the common refinement, and occupied-cell counts at q=0 are comparable. Their Shannon entropies differ by at most the log of the overlap bound.

In the (B,f(B)) grid the first coordinate identifies j exactly. Translate the second coordinate independently in each row by f(j)-1, then replace its scaled second coordinate by j R_l(t)/r. These changes again have constant grid overlap (row j is retained); conditional on j the ideal second coordinate is the evenly spaced grid 0,j/r,...,j(r-1)/r. For j=0 it is one atom. For 1≤j≤r, exactly j cells are occupied, each containing floor(r/j) or ceil(r/j) points; for j≥r every point has its own cell. Consequently the conditional row power sum is comparable to min(r,j+1)^(1-q). Each row has probability 1/m. This proves (1), including r=1. For Shannon, the conditional row entropy is log2 min(r,j+1)+O(1), and its average over j is log2 min(r,m)+O(1) (sum log j=m log m-O(m), or bound the deficit over j<r by O(r/m)). Therefore H_1=min(2s,k)+O(1).

## Explicit spectrum (bits)

Let H_q=(log2 sum p_C^q)/(1-q), with entropy specializations at q=0,1,infinity.

* 0≤q<2: H_q=min(2s,k)+O_q(1).
* q=2: sum p_C² ≍ 2^(-2s)(1+min(s,k-s)) + 2^(-k), whence H_2=min(k,2s-log2(1+min(s,k-s)))+O(1).
* q>2: sum p_C^q ≍ 2^(-q s)+2^(-(q-1)k), so H_q=min(q s/(q-1),k)+O_q(1).
* H_infinity=s+O(1): every row has mass 1/m and the j=0 row puts its entire mass into at most a fixed number of cells.

The sums follow by the integral test on j^(1-q), splitting at r; for q=2 the harmonic row bank gives the logarithm, while for q>2 the first few rows dominate until the uniform atom floor wins. A constant-fraction width change costs only O_q(1) entropy. One endpoint atom of mass 2^-k likewise does not affect these estimates (for q<1 use the many occupied cells; for q>1 it is bounded by the uniform atom contribution; at q=1 its contribution is O(k2^-k)).

Thus for q>2 the saturation precision is s≈(q-1)k/q rather than k/2. Collision (q=2) has a logarithmic delay of (log2 k)/2 near the midpoint. Shannon typical dimension and worst-cell information are genuinely different even for two nonproportional, jointly invertible signatures. The zero-prefix row, not a nontrivial exact H collision, supplies the extreme mass. No implication of individual signature injectivity.

## Exact replay

The following integer recurrence and split check enumerate 2,097,152 (k,s,B) triples for 1≤k≤16. The q=2 grid checks can be reproduced with the integer sum of squares of bin counts; the theorem concerns arbitrary nondegenerate fixed joint signature matrices by bounded overlap, not just these coordinates.

```js
let N=1<<16, f=new Int32Array(N); f[0]=1;
for(let b=1;b<N;b++){let j=b>>1;f[b]=f[j]+((b&1)?0:j+(j&1))}
let checks=0;
for(let k=1;k<=16;k++)for(let s=0;s<=k;s++){
  let m=1<<s,r=1<<(k-s),count=new Map();
  for(let b=0;b<(1<<k);b++){
    let j=Math.floor(b/r),t=b%r,rev=0;
    for(let i=0;i<k-s;i++)rev=2*rev+1-((t>>i)&1);
    if(r>1&&f[b]!==f[j]+f[t]-1+j*rev+(1-((t>>(k-s-1))&1))*(j&1))throw Error("split");
    checks++;let key=j+","+Math.floor(f[b]/r);
    count.set(key,(count.get(key)||0)+1);
  }
  let collision=0,high=0;for(let v of count.values()){collision+=v*v;high=Math.max(high,v)}
  if(k===16&&[4,8,9,10,12,16].includes(s))console.log(s,count.size,collision,high);
}
console.log(checks)
```

At k=16, s=8 the occupied cells number 31052 and H_2≈13.300624 bits; s=9 gives 56589 cells and H_2≈14.854147; s=12 gives 65399 cells and H_2≈15.984541. The maximum count at these three widths is respectively 256,128,16. These are exact finite counts with logarithms evaluated for display.

## Cross-topic lenses

* The [Session 201 proof](https://github.com/eliottcassidy2000/math/blob/main/session201/digital-graph-obstruction/PROOF.md) supplies the exact source recurrence and adjacent-bit correction; mere regularity of digit recurrence does not establish graph regularity.
* [November two-ended displacement signature](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_cone_collision_placement_20261115/TWISTED_LATTICES.md) already distinguishes shared physical digits from independent addresses. Here row conditioning retains the same low word rather than multiplying independent endpoint marginals.
* [Mondrian hidden-fold higher collision moments](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-hidden-fold-higher-collision-moments.md) likewise has a q=2 transition, but its critical fiber is a p-adic valuation shell, whereas the present one is a real small-prefix row.
* [Stationary real–ternary Rényi grid spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-stationary-renyi-grid-spectrum.md) instead gives a half-log deficit for every finite q>1/2 in a different stationary law; one cannot transfer that exponent to this binary two-coordinate carrier. Both require actual common fiber multiplicities, not an entropy computation on separate coordinate marginals.
