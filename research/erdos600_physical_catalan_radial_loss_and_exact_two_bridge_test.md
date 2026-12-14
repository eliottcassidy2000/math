# A radial bound for the physical Catalan loss, and an exact two-bridge test

[The all-center charge identity](https://github.com/eliottcassidy2000/math/commit/12f5eabf5a59ff111c78f79d17d5e79169c74004) tracks every defect in a marked tripartite fibre, and the [Catalan period atlas](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db) separates its exact width classes. [The recent physical spectrum test](https://github.com/eliottcassidy2000/math/commit/8902b65914ea6825dcf4a5ea8f1c83923bb4603f) depends on low-loss labels, not merely the size of the residue group. The following gives two unconditional pieces of that spectrum, but not the uniform normalized bound it asks for.

Use center width 2k≥4, page cap K≥2, Catalan number C, residue period p=2k+1, and local relaxed slope γ=(K+2)k(k+1)/p. Let ℓ(s) be the eventual loss on widths (Cu,Cv) with s=u+v mod p, in the flexible central chamber. Write d_p(s) for the distance of a representative to pZ. Then
```
(K C/(33 k²)) d_p(s) ≤ ℓ(s) ≤ (K+1)k C d_p(s).
```
In particular even the cheapest nonzero loss grows at least exponentially in k up to polynomial factors for fixed K. The fractional-part grid alone does not suggest the correct scale.

## Lower bound: the type graph controls total width deviation

For a genuine local chart, write Δ=γ(b+c)−|E|, let I count isolated large-shore vertices, let M count missing pages on existing center spokes, and put A=M+2 Σ x over nontight cross edges, with x their page counts. The charge identity implies
```
A ≤ 8k² Δ,      I ≤ Δ/γ.
```
Indeed each spoke deficit has coefficient α_s=(γ−s)/(Ks)≥1/(2p) for type size 1≤s≤2k. For a cross edge with x=1, the smallest nonzero penalty occurs either at total size ≤2k (where it is at least 1/p) or at the next product (k−1)(k+2) for total 2k+1 (giving at least 2/((k−1)(k+2))). Both charge at least 2/(8k²). For x≥2, the unrounded gap estimates in the charge proof give γ−(2+K/x)st/(s+t)≥(K−(K+2)/p)/4≥3K/20. Multiplying by (x/K)(1/s+1/t) gives penalty at least 3x/(20k)≥2x/(8k²). These estimates treat counts of actual pages on actual edges; no fractional contact is used to move a deficit.

For each of the two tight orientations let n_X count **all** vertices of a compatible type. Across a tight pair X,Y the contact count m_XY gives deficits K n_X−m_XY and K n_Y−m_XY. Their sum bounds K|n_X−n_Y|. The total of these deficits over the two type graphs is at most A, since a spoke with a tight partner can lose tight pages only through unused budget or a nontight page. Also every nonisolated vertex outside the two tight orientations consumes at least K of A (all of its spokes have no tight pages). Thus the combined edge variation in the two profiles is ≤A/K, and at most A/K nonisolated vertices are off-type.

The type graph is inclusion between k-sets and (k−1)-sets of a 2k-set, after complementing the opposite types. Its normalized adjacency has second eigenvalue √((k−1)/(k+1)): the inclusion matrix B satisfies BBᵀ=kI+Adj(J(2k,k)), and the [Johnson spectrum](https://arxiv.org/pdf/1912.10571) gives second Johnson eigenvalue k²−2k. The normalized gap is at least 1/(k+1). For a subset X, applying the gap to its indicator shows its edge boundary has size at least the gap times vol(X)vol(Xᶜ)/vol(all); degrees are at least k. Hence the boundary is at least (1/3)min(|X|,|Xᶜ|) for k≥2. The discrete coarea identity at an integer median now gives Σ_X|n_X−m|≤3 Σ_XY|n_X−n_Y| in each orientation. Specifically each nonzero superlevel above the median, or sublevel below, has at most half the vertices and is charged by its boundary.

Use the two medians as integer tight multiplicities for a *lattice vector*; no claim is needed that their medians alone give valid finite tight blocks. The distance of (b,c) to this vector in l₁ is at most 3A/K+A/K+I≤33k²Δ/K (since γ>K). Every such vector has sum divisible by C p, whereas b+c=C(u+v). Its l₁ distance is therefore at least C d_p(s). This proves the lower bound without having to enlarge the chart or choose an eventual profile.

## Upper bound: add isolates or delete separated copies

For a positive short representative s, subtract Cs from one shore width, realize deep tight blocks in the resulting zero class, and add Cs isolates; price γ C s. For a negative representative −d, add C d to one shore width, realize a deep tight chart there, and delete C d copies of one k-type on that shore. Use cyclic K-regular bipartite contacts for each partner, choosing the deleted copies at mutual spacing at least K in a sufficiently deep pool. No opposite vertex loses more than one page on a given spoke from this deletion. Since K≥2, all surviving spokes still have a page, and every surviving cross edge still has its page. The lost edges number exactly (K+1)k C d, so after subtracting the relaxed slope change the price is ((K+1)k−γ) C d. Taking the shorter signed representative proves the upper bound.

## Two bridges: an exact involution test at the cheapest trial

Suppose p is prime and p does not divide K+2. The fractional parts of ℓ(s) equal γ C s mod 1 and are all distinct: C is nonzero mod p by the factorial formula for Catalan(k), and k(k+1) is nonzero mod p. Thus the minimum nonzero loss δ has a unique label b*. Put T={s/b* : ℓ(s)≤2δ} in F_p.

There are two nonzero bridge coefficients for which the trial assigning b* on both bridges is the unique optimum with nonzero mass iff some orbit of the involution x↦x/(x−1) on F_p outside {0,1} misses T entirely. Scale the coefficients to (1,t) with t≠0,−1. The target is (1+t)b*. Every other affordable vector must use at most one nonzero label (uniqueness of b* rules out any different vector with two nonzeros). The two single-bridge labels, divided by b*, are 1+t and 1+1/t, which form the stated orbit, possibly fixed at 2. The coefficient realization is the [protected thick model](https://github.com/eliottcassidy2000/math/commit/4ed017a7c06d7feb13524d86ed8b39b2925edccb). This criterion is exact for the specific two-cheapest-label trial, not for all ways to force support in two bridges. The fixed orbit {2} is always hit by subadditivity. In the [four-center cap-two physical entries](https://github.com/eliottcassidy2000/math/commit/46c7266e5138c3953a40cbbbd7270ac01febd560), b*=1 with δ=8/5 and ℓ(4)=12/5, so 4 hits the only other orbit {3,4} at p=5. The two-cheapest-label trial therefore fails there, without needing the exact entries at residues 2 and 3.

The radial lower bound also rules out [the small-minimum route η=O(1/p)](https://github.com/eliottcassidy2000/math/commit/bba1e44365a3a2155755c875e2784f693e38dabf) for this chart along growing k: η=δ≥KC/(33k²). It does not decide whether the *normalized* spectrum still has a bounded partition function or whether the involution condition holds on any infinite physical family.

These results use only the marked chart. Nothing here proves the thick-chart reduction or unrestricted Erdős #600.

## Replay

Checks the exact pointwise inequalities behind A≤8k²Δ, using integer arithmetic on 1,115,364 admissible type cases. The coarea and physical deletion arguments are separate from this replay.
```js
let checks=0;
for(let k=2;k<=24;k++)for(let K=2;K<=17;K++){
 const p=2*k+1,g=(K+2)*k*(k+1);
 for(let s=1;s<=2*k;s++){
  if(8*k*k*(g-p*s)<p*K*s)throw Error('missing page');
  for(let t=1;t<=2*k;t++)for(let x=1;x<=Math.min(s,t,K);x++){
   if(s+t-x>2*k)continue;
   const pen=x*((g-p*s)*t+(g-p*t)*s)-K*p*s*t;
   if(!pen){
    if(x!==1||Math.min(s,t)!==k||Math.max(s,t)!==k+1)throw Error('tight');
   }else if(pen*8*k*k<2*x*K*p*s*t)throw Error('defect');
   checks++;
  }
 }
}
console.log({checks});
```
