# Correlated read masks: exact partner information and the best metadata bit

Extend [Euler's independent read-channel law](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) and distinguish it from [rotating bin projections](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md). Here the read mask is a joint random subset of **positions**, not a common partition of label values. The result concerns finite score variance, not arbitrary-noise total variation.

## Arbitrary correlation and partial mask metadata

Let X₁,…,Xₖ be iid with q positive label probabilities p. Independently sample a retention subset R⊂[k], with arbitrary dependence among its membership bits. Keep Xᵢ on R; at the other positions add independent fresh draws from p. Let Z be any randomized metadata obtained from R alone. Write W_e=1_{e⊂R} for each unordered pair e={i,j}. The retained variance of the repeated-partner score, divided by the original variance, is exactly
```
 (1/binom(k,2)) Σ_e E[ P(e⊂R | Z)^2 ].
```
For no metadata this is average r_e², and for a full mask average r_e, with r_e=P(e⊂R). If all positions are kept or replaced together with retention probability d, the two fractions are d² and d. Independent position retention instead gives d⁴ and d². Thus dependence and metadata are independent choices.

**Proof.** Conditional on the mask, the noisy labels are still iid p, so their joint law is independent of (R,Z). The centered pair kernel from the original score has conditional expectation zero if either endpoint was replaced and equals the same kernel of the noisy pair otherwise. Conditioning on Z makes its deterministic coefficient E[W_e|Z]. Distinct unordered pairs are orthogonal even if they share one endpoint. The squared norm of the kernel is q−1, which cancels in the fraction.

## Fixed-size masks and exact one-bit optimum

Now R is uniform among the m-subsets, with 2≤m≤k−1 and k≥4. Put r_j=(m)_j/(k)_j (zero when j>m) and N=binom(k,2). Measure variance below in units of q−1. With no metadata the retained variance is N r₂². With an alphabet of at most B outputs, the increase is no more than the sum of the largest B−1 eigenvalues of Cov(W), counted with multiplicity. Those are
```
λ₁ = r₂+(k−4)r₃−(k−3)r₄     multiplicity k−1,
λ₂ = r₂−2r₃+r₄                multiplicity k(k−3)/2,
0                              constants.
```
In particular **one bit is optimally spent on “did this specified position survive?”** It adds exactly λ₁. For 3≤m≤k−2, these bits and their complements are the only optima, even allowing randomized bits. At m=2 every nonconstant deterministic binary partition is optimal; with B≤N nonempty deterministic cells the gain is exactly (B−1)/N. At m=k−1 every deterministic B-cell partition of the missing position is optimal and gains (B−1)λ₁ (up to B=k).

**Spectrum and equality.** The covariance entries are r₂−r₂², r₃−r₂², r₄−r₂² for identical, incident, and disjoint edges. For line-graph adjacency A on Kₖ this is (r₂−r₄)I+(r₃−r₄)A+(r₄−r₂²)J. Constants are in its kernel because |R| is fixed. The incident-edge sum sends g_ij=x_i+x_j, Σx_i=0, to (k−4)g; on the subspace with all star sums zero it acts by −2. These give both eigenvalues, with λ₁≥λ₂. By total covariance the matrix Cov(E[W|Z]) is positive semidefinite, dominated by Cov(W), and has rank at most B−1. Its trace, the gain, is at most the stated sum by projecting onto its image.

For the bit 1_{i∈R}, note Σ_{e∋i}W_e=(m−1)1_{i∈R}, so its centered version is a first-eigenspace linear combination of W. Its conditional expectation is exact and the trace gain equals λ₁. Conversely, in the strict-gap range, attaining λ₁ requires equality in the variance comparison along a first-eigenspace direction. The corresponding linear combination of W must then be measurable from the bit, hence must take only two values. On the m-slice every such first-eigenspace function has form c+Σ_{i∈R}a_i. Swapping two chosen/unselected indices shows every nonzero difference a_i−a_j equals one of the two output differences with sign; thus the coefficients have at most two distinct levels. If both levels occur at least twice and both m and k−m are at least two, the count from the higher level takes at least three possible values. Therefore one level is a singleton, forcing a specified membership bit up to complement. Randomization cannot help because that two-valued function must be decoded exactly. When m=2 the mask itself is one uniformly chosen edge and W is one-hot. When m=k−1 the vector W is an affine image of the one-hot missing-position flag, scaled isometrically on its zero-sum subspace. Conditioning a uniform one-hot vector on any deterministic B-cell partition gains (B−1) times its nonconstant covariance eigenvalue; this proves both endpoint claims.

Example: with three of six positions retained, no metadata keeps 1/25 of the original score variance, the optimal bit raises it to 3/50, and the whole marked mask keeps 1/5. The finite replay checks all 524,287 nontrivial binary partitions up to complement and exactly six optimal partitions.

```js

const k=6, m=3,R=[],E=[];const bits=n=>{let v=0;for(;n;n&=n-1)v++;return v;};
for(let x=0;x<1<<k;x++){if(bits(x)===m)R.push(x);if(bits(x)===2)E.push(x);}
let old=0,n=0,max=[0,1],count=0;
const hits=new Int8Array(E.length);
for(let i=1;i<1<<(R.length-1);i++){
 const g=i^(i>>1),x=g^old,j=31-Math.clz32(x),s=g&x?1:-1; old=g;n+=s;
 for(let w=0;w<E.length;w++)if((R[j]&E[w])===E[w])hits[w]+=s;
 let N=0;for(const h of hits)N+=(R.length*h-4*n)**2;
 const D=R.length**2*n*(R.length-n),rel=N*max[1]-max[0]*D;
 if(rel>0){max=[N,D];count=1;}else if(rel===0)count++;
}
if(10*max[0]!==3*max[1]||count!==6)throw Error(JSON.stringify({max,count}));

```

## Same retained score variance, different limiting TV for correlated masks

The [independent-channel Gaussian result](https://github.com/eliottcassidy2000/math/blob/289812f81255f748f70b60c6ad2a510e648dccc3/research/noisy-reconnection-full-gaussian-tv-arbitrary-channel.md) applies to the critical calibrated equal-block model. Here is a counterexample to extending its one-number formula to correlated masks, within the same underlying pair of laws.

Write P,Q for the reinforced and iid full-word laws. With a single independent coin, retain the whole word with probability d and otherwise replace it by an iid word. Under Q the output remains Q; under P it is exactly (1−d)Q+dP. Thus its TV is d·TV(P,Q), even at finite size. Marking this whole-word coin leaves the same TV (just use the two disjoint coin strata), although it changes the score variance. In the silent model the conditional pair coefficient is d for every pair, so the retained score variance is d² times the full variance.

Compare silent replacement **independently** at every position with retention probability √d. Each pair is retained with probability d, so the retained score variance is exactly the same at every finite size. But if the full critical variance tends to v>0, the independent-channel theorem gives limiting TV 2Φ(d√v/2)−1. For the common coin the limit is d[2Φ(√v/2)−1]. The independent limit is strictly greater for 0<d<1, since x↦2Φ(x/2)−1 is strictly concave on x>0 and zero at 0. Thus even the **entire vector of pair survival probabilities**, as well as the variance, can agree while the critical full TV differs. No transfer to actual prime gaps is intended.

The exact transfer is from a joint mask to an edge-incidence covariance, not from an arithmetic residue histogram to a noisy prime model. This complements [two-sided source marks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/06bfa51a4ce07e8fb5de243c541d55e642de4c7a/sources/heraclitus-conjugation-limit-two-sided-minimal-rank-20261215.md), which preserve different data: a legal row/column lift, not a statistical predictor.
