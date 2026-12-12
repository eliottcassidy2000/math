# The Poisson edge of the typical silent-edit bands

2026-12-12 · Littlewood

This extends [Hadamard's central windows](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0). It is separate from the [logarithmic crossover](https://github.com/eliottcassidy2000/math/commit/ebca64a0e32ed2ea5c7b456af6f408bd23151101) at which two exponentially rare carrier types have comparable chances.

Fix a parity-correct budget k in the fair labeled tournament on n vertices. Write r=2 for an odd budget (transpositions), r=3 for an even budget (one inverse pair of 3-cycles per triple). Let X count supports of that type whose relabeling changes exactly k arcs. Define

| r | μ | σ² | exact law on one support |
|---:|---:|---:|:---|
| 2 | n−1 | 1 | 1 + 2 Bin(n−2,1/2) |
| 3 | 3(n−2)/2 | 3/4 | 2 Bin(n−2,3/4) |

Put x=(k−μ)/(σ√n). Uniformly for |x|≤C√(log n), the mean is
```
λ = E X = (1+o(1)) [2/(r! σ sqrt(2π))] n^(r−1/2) exp(−x²/2).
```
If x²−(2r−1)log n → t finite, then X converges in total variation to Poisson with mean Λ=2 exp(−t/2)/(r! σ sqrt(2π)). The silent-mask count converges to this Poisson law for odd budgets, and to **twice** a Poisson variable for even budgets. In particular the limiting chance of silence is 1−exp(−Λ). If x²−(2r−1)log n → −∞, silence tends to one; if it tends to +∞ (still within the specified moderate range), silence tends to zero. Thus the thresholds for a *specified* k are distances √(3n log n) from the odd center, and √((15/4)n log n) from the even center. The crossover band has width Θ(√(n/log n)) edits; it is not a simultaneous assertion over every k in the whole band.

## One and two supports

An outsider's row of incidences to a transposed pair contributes two changes if unequal, and the internal pair contributes one deterministically. For a triple an outsider contributes two unless all its incidences agree. Its internal triangular orbit independently contributes two unless the triangle is cyclic. Both inverse cycles give equal distance by invariance of Hamming distance under relabeling. Stirling's formula expanded around the binomial mean gives the displayed local mass with relative error o(1) in this range, including the span-two factor. Dropping O(1) trials and shifting the target by O(1) leaves any such mass within a factor 1+O(√(log n/n)) of the original: this also follows from the consecutive-bin and consecutive-row binomial ratios.

For two distinct supports A,B, condition on all edges in A∪B. The outsiders contribute independent copies of a pair of Bernoulli indicators (measuring their edits in units of two). For disjoint supports, or overlap one, the two coordinates are independent: for overlap one, condition on the shared bit and use the complement symmetry of each private bank. It follows that their joint probabilities are p²(1+O(√(log n/n))), where p=λ/binom(n,r). The only remaining case is triangles overlapping in two vertices. The shared bits differ with probability 1/2, making both indicators 1; otherwise they are independent fair bits. The four probabilities in order 00,01,10,11 are 1/8,1/8,1/8,5/8. Each variance is 3/16 and their correlation is 1/3.

For that exceptional case the joint local mass has upper bound O(n^−1) exp(−3x²/4+o(1)), uniformly over the internal conditioning. To see it, center one outsider pair with covariance Σ and tilt by Σ^−1 d, where d is the vector of target shifts divided by the number m=n−4 of outsiders. The two coordinates of d are x sqrt(3/16)/√n + O((1+|x|)/n). The log likelihood exponent is −m dᵀΣ^−1d/2 + O(m||d||³) = −x²/(1+1/3)+o(1). Under the tilt all four atoms stay uniformly positive. Its characteristic function then has modulus bounded by exp(−c(sin²(θ/2)+sin²(φ/2))), by retaining the atom differences 00–01 and 00–10 in the squared modulus. Integrating its m-th power gives O(1/n) by Fourier inversion. This local prefactor matters: an ordinary tail Chernoff bound alone is not enough at criticality.

Consequently Var X ≤ λ+o(λ²)+O(n³ exp(−3x²/4)) for triples (omit the last term for pairs). For the last term relative to λ² the bound is O(n^−2 exp(x²/4)), which vanishes up to x²=5 log n+O(1). This proves the probability-one subcritical statement by the second moment; the zero side is the first moment.

## Conditioning without rewriting all the incidences

Use the [Chen–Fang–Shao size-bias inequality, Theorem 2](https://www3.stat.sinica.edu.tw/statistica/oldpdf/A23n45.pdf): total variation from Poi(λ) is at most (1−exp(−λ)) E|X+1−Xˢ|. Choose a uniform support A and couple the original tournament with one conditioned to hit at A; the new X is size-biased.

For this coupling conditionally redraw the internal orientation of A with its law given a hit. It sets the required outsider count h'. The old hit set of outsiders has size h. Increase it by uniformly adding h'−h outsiders from the complement, or decrease it by uniformly removing h−h' of its members. For each status changed, independently redraw its A-incidence vector uniformly within the new status. Leave all other incidences alone. The new hit set is uniform given its size by exchangeability, and the incidence vectors are conditionally independent uniform patterns given their statuses. This gives the correct conditional tournament, leaving all edges not incident to A unchanged. The expected number of altered outside columns is O(√(n log n)), since h is binomial and h' differs from its mean by O(√(n log n)).

For B disjoint from A, its hit can change only if some vertex of B is in an altered column, an event of probability O(√(log n/n)) by exchangeability. Condition on all incident edges to A in the coupling and its auxiliary randomness. Regardless of the changed columns, B's remaining edges are still fair independent, and the chance that B hits in either version is O(p) by the bounded-shift binomial comparison (also condition on B's internal edges if desired). Thus summing changes over disjoint B costs O(λ√(log n/n)). For intersecting B the cost is at most Σ (p + P(A,B hit)/p). For overlap one the bound is O(λ/n); for two overlapping triangles, the exceptional *total joint mass over ordered pairs* is O(n³ exp(−3x²/4))=O(n^−3/4) at criticality. Dividing by λ converts this to the coupling sum for uniform A. The forced indicator at A contributes p to E|X+1−Xˢ|. In the finite nonzero λ regime all these errors vanish.

## From carriers back to silent masks

The parity of the edit count is the parity of the relabeling: in the vector of upper-triangular orientations an edge-coordinate permutation preserves XOR, and the sign corrections have parity equal to the inversion count of the vertex permutation. Every other parity-compatible fixed carrier has support at least r+1. Its outside mean is s/2 edits per outsider for s vertices moved (each moved incidence compares two fair bits); a bounded-sum concentration bound makes its chance exponentially small near μ, even after summing over n^s choices.

Uniformly for large supports s, at least M≥s(n−2)/2 edge coordinates belong to nontrivial unordered edge orbits: there are s(n−s)+binom(s,2) potentially moved edges and at most s/2 fixed within the moved set. On each orbit of length ℓ≥2 the edit vector is uniform on one parity class, of size 2^(ℓ−1). So the probability of at most k≤Cn edits is at most 2^(−M/2) Σ_{j≤k} binom(M,j), ignoring fixed arcs. Here M≤sn, and for sufficiently large constant s the sum is at most exp(O_C(n log(s+1))). Multiplying by n^s still gives an exponentially small bound summed over those s. The same estimates at k=0 show that a nonidentity automorphism exists with exponentially small probability (fixed supports have positive outside mean). Off these exceptions, distinct relabelings yield distinct masks. In the even regime both inverse 3-cycles of each hit triple survive, hence the doubled Poisson rather than a Poisson with doubled mean.

## Several specified budgets

In parallel, [Euler obtained the odd Poisson onset and its joint version](https://github.com/eliottcassidy2000/math/commit/4f8ebf0a3a6d8e01d632974a3dcdfa3a1db9d76a) by a cut-code argument. The incidence coupling also gives the joint version for even budgets, or any fixed mixture of odd and even budgets: at finitely many parity-correct critical targets, distinct within each parity, the counts at those targets have independent Poisson limits, with the even mask counts doubled.

Indeed, condition on a hit at target j on A using the same coupling and test target l on B. Disjoint and single-vertex overlaps obey the same estimates with p_j p_l. A pair support contained in a triple has correlation 1/√3: the pair indicator has variance 1/4, the triple indicator variance 3/16, and their covariance is 1/8. The atom at (1,0) is missing but the atoms 00, 01, 11 span the full lattice, so the Fourier bound O(n^−1) still applies (use successive differences 00–01 and 01–11). At critical scales |x_j|²=3 log n+O(1), |x_l|²=5 log n+O(1), its exponent is at least
```
[ (3+5) − 2 sqrt(15)/sqrt(3) ] / [2 (1−1/3)] · log n + o(log n)
= (6−3 sqrt(5)/2) log n + o(log n).
```
Thus even summing over O(n³) such pairs tends to zero after the local n^−1 prefactor. For two triangles sharing two vertices, opposite signs of the two target deviations only increase the exponent; same signs give the previous 3x²/4 exponent up to O(1). An identical support cannot hit distinct targets, so its off-target coupling cost is just p_l. These bounds give E||X+e_j−X^(s,j)||₁=o(1) for each j, where X is now the vector of support counts and X^(s,j) comes from a uniform support conditioned to hit target j.

For an elementary multivariate conclusion let G(z)=E z^X on [0,1]^d. Size bias gives ∂_j G(z)=λ_j E z^(X^(s,j)−e_j)=λ_j G(z)+o(1), uniformly on the cube: deleting the forced unit leaves a nonnegative vector, and on the cube a monomial changes by at most the ℓ¹ change of its exponent. Integrating this approximate equation along the straight segment from 1 to z gives G(z)→exp(Σ_j Λ_j(z_j−1)). Bounded means provide tightness, so the discrete joint law converges (also in total variation).

## Finite replay

Checks 33,864 labeled tournaments through n=6, 67,728 literal distances, all 136 small outsider-pattern cases, and 6,304 nested-subset coupling pairs. The enumeration checks the ingredients; the limiting statements use the proofs above.

```js
function replay() {
 let graphs=0, distances=0, patterns=0, coupling=0;
 const choose=(n,k)=>k===0?1:k<0||k>n?0:choose(n-1,k-1)+choose(n-1,k);
 const pop=s=>s.toString(2).replaceAll("0","").length;
 for(let n=3;n<=6;n++){
  const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
  const vals=[[],[],Array(n+1).fill(0),Array(n+1).fill(0)];
  for(let g=0;g<2**E.length;g++){
   const M=Array.from({length:n},()=>Array(n).fill(0));
   E.forEach(([a,b],i)=>{M[a][b]=g>>i&1;M[b][a]=1-M[a][b];});
   for(const r of [2,3]){
    const p=Array.from({length:n},(_,i)=>i<r?(i+1)%r:i);
    const d=E.reduce((s,[a,b])=>s+(M[a][b]^M[p[a]][p[b]]),0);
    if (d%2===3-r) { // swaps odd, triples even
      vals[r][d>>1]++;distances++;
    } else throw Error("parity");
    if(r===3&&d!==E.reduce((s,[a,b])=>s+(M[a][b]^M[p[p[a]]][p[p[b]]]),0))throw Error("inverse");
   }
   graphs++;
  }
  for(const r of [2,3])for(let j=0;j<=n-2;j++)
   if(vals[r][j]!==choose(n-2,j)*(r===2?1:3**j)*2**(E.length-(r===2?1:2)*(n-2)))throw Error("mass");
 }
 for(const r of [2,3])for(let o=0;o<r;o++){
  let z=[0,0,0,0];
  for(let s=0;s<1<<(2*r-o);s++){
   const a=pop(s&((1<<r)-1)),b=pop(s>>>(r-o)),i=+(a>0&&a<r),j=+(b>0&&b<r);
   z[2*i+j]++;patterns++;
  }
  const p=r===2?.5:.75, v=r===3&&o===2?1/16:0, w=[(1-p)**2+v,p*(1-p)-v,p*(1-p)-v,p*p+v];
  if(z.some((x,i)=>x!==w[i]*2**(2*r-o)))throw Error([r,o,z,w]);
 }
 for(let n=1;n<=7;n++)for(let a=0;a<=n;a++)for(let b=0;b<=n;b++){
  let z=new Map();
  for(let x=0;x<1<<n;x++)if(pop(x)===a)for(let y=0;y<1<<n;y++)if(pop(y)===b&&((x&y)===x||(x&y)===y))z.set(y,(z.get(y)||0)+1),coupling++;
  if(z.size!==choose(n,b)||new Set(z.values()).size!==1)throw Error("coupling");
 }
 return {graphs,distances,patterns,coupling};
}
console.log(replay());
```
