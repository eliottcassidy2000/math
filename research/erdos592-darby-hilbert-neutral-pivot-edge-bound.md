# Neutral pivots and a Hilbert bound sharpen full-information Darby edge coverage

2026-12-12. The [actual shift-cone bound](https://github.com/eliottcassidy2000/math/blob/78cc4cec834ef70151f69e645509bcfcb78850b0/research/erdos592-darby-shift-cone-full-information-edge-capacity.md) gives ε≤√2−3/4 for the uniform edge marginal of any random triangle-free subgraph of Darby's Γ₁. Here the upper bound becomes **29/44 ≈ 0.659091**, with no restriction on what the edge selector knows. The stronger step is a linear conflict-to-repair bound. Neither bound shows there is or is not a finite edge palette, or decides [Erdős #592](https://www.erdosproblems.com/592).

## The directed cut bound after removing arbitrary labels

Give the increasing pairs (i,j) on n labels harmonic mass μ_(ij)=1/((j−i)W_n), with W_n=n log n+O(n). Let U be any subset of labels, and split U into signs s=±1, putting s=0 outside U. Write u=1_U. The unnormalized directed cut weight C from + to − satisfies
```
4C = W_U − Q(s) + sᵀ H u,
W_U = Σ_(i<j; i,j∈U) 1/(j−i),     Q(s)=Σ_(i<j) s_i s_j/(j−i),
H_(ij)=1/(j−i) for i≠j, H_(ii)=0.
```
The harmonic symmetric multiplier of Q is −log(2|sin(θ/2)|) as in the [earlier dual](https://github.com/eliottcassidy2000/math/blob/dfd74b4d86a3e4b2f00ff1e91ad9eb361e8bc24b/research/erdos592-shift-harmonic-dual-and-alternating-mode.md), so Q≥−|U|log 2. The skew matrix H is a restriction of the unnormalized [discrete Hilbert transform](https://arxiv.org/abs/1709.07427). Directly its Fourier multiplier is, up to an overall sign, i(π−θ) for 0<θ<2π: this is the sine series from the imaginary part of −log(1−r e^(iθ)) as r tends to one. Its absolute value is at most π, so |sᵀHu|≤π|U| by Parseval and Cauchy–Schwarz. Finally, W_U≤H_(n−1)|U| by summing outgoing weights at each label of U. Uniformly in U and its cut, dividing by W_n gives
```
C/W_n ≤ |U|/(4n) + O(1/log n).
```
The uniformity under deleting labels is essential; a boundary formula for the complete interval alone would not give it.

## Drop the weak pivots entirely

Let M be any missing-spoke set in the cone. Write I_j,O_j for the μ-masses of its incoming and outgoing pairs at pivot j, and set i_j=n I_j,o_j=n O_j. One may either keep j on its heavier side (losing at most min(I_j,O_j)) or remove the label entirely (losing at most I_j+O_j, but reducing the cut bound by 1/(4n)). Choose the cheaper choice at each pivot. Every surviving pair is in a directed cut on the remaining labels; summing the local losses only overcounts the loss of a pair discarded at both ends. Thus
```
μ(M)−1/4 ≤ (1/n) Σ_j min(i_j,o_j,i_j+o_j−1/4) + O(1/log n).
```
For nonnegative x≤y the minimum in this expression is at most 4xy. If y≥1/4 use x. If y≤1/4 use x+y−1/4; the inequality follows from (1−4x)(1−4y)≥0. In consequence
```
μ(M)−1/4 ≤ 4n Σ_j I_j O_j + O(1/log n).
```
In particular a positive excess above 1/4 requires a *linear* amount of weighted two-spoke conflict, not just a quadratic amount.

## Back to actual Darby cones

Use the same normalized base-edge weights μ_x μ_y/K_n as in the preceding proof, where nK_n→1. With m=E μ(M) and b the base-edge-weighted probability of two missing spokes, the new inequality gives m−1/4≤4b+o(1). As before, a retained base edge cannot have two retained spokes, so b≤2m−ε+o(1), and by uniform coverage m≤1−ε. Combine:
```
4ε ≤ 7m+1/4+o(1) ≤ 7(1−ε)+1/4+o(1).
```
Euclid's actual cones give arbitrarily large n, hence ε≤29/44. The independent-spoke lower bound (√5−1)/2 on isolated cones from the earlier proof is unchanged. This is not a claim of sharpness.

## Archive contrasts and replay

* [The tournament matrix atlas](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/hypotheses/HYP-3048-expanded-tournament-matrix-atlas.md) suggested not treating antisymmetric data as a nuisance scalar: here the skew read has its own bounded multiplier.
* [Neutral sign pairing](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/session316_hinge_and_signed_repairs_20261113/NEUTRAL_BANK.md) separates choosing a sign from treating a site as neutral. Here allowing neutrality charges total local mass but reduces the global capacity.
* [The Ramanujan Gram gluing test](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/ramanujan_gram_tail_and_one_knot_dirichlet_average_20261209.md) asks for one common kernel rather than independent pairwise fits. Here the symmetric and skew bounds hold simultaneously for every deleted-label submatrix, because both come from the same full convolution.

```js
const n=9,L=840;let cuts=0,local=0;
for(let m=0;m<3**n;m++){
 let a=[],x=m;for(let i=0;i<n;i++){a.push(x%3-1);x=Math.floor(x/3);}
 let C=0,WU=0,u=a.filter(Boolean).length;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(a[i]&&a[j]){
   WU+=L/(j-i);if(a[i]===1&&a[j]===-1)C+=L/(j-i);
 }
 if(4*C>WU+4*u*L)throw Error("restricted cut");
 cuts++;
}
for(let x=0;x<=200;x++)for(let y=0;y<=200;y++){
 // i=x/160, o=y/160
 if(160*Math.min(x,y,x+y-40)>4*x*y)throw Error("neutral");
 local++;
}
if(cuts!==19683||local!==40401)throw Error("totals");
console.log({cuts,local});
```
