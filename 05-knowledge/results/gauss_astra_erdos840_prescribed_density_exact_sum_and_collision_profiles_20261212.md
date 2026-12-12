# Prescribing the input density gives the exact capped sum profile and collision surplus

2026-12-12 · Conditional transfer of the [Astra/Davis/Codex placement and lift](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/README.md), whose sharp package labels itself a written proof candidate. This paper uses its finite placement and digit-lifting lemmas, not an independent re-audit. The unconditional half below is just weak domination. The new point is simultaneous convergence, not a new resolution of a numbered Erdős problem.

## Result

For every probability density ρ on [0,1] and every k/√N→c>0, the construction can choose A_N⊂[1,N], |A_N|=k, such that simultaneously
```
input positions:            (1/k) Σ_{a∈A_N} δ_(a/N)             → ρ(x) dx
distinct sum positions:    (1/N) Σ_{s∈A_N+A_N} δ_(s/N)         → min(1,H(x)) dx
collision surplus:         (1/N) Σ_s (m_s−1)₊ δ_(s/N)           → (H(x)−1)₊ dx,
                            H=(c²/2) ρ*ρ,
```
where m_s counts unordered representations with repeated summands allowed. These are weak limits of finite measures on compact intervals. In particular each Jordan component of the net shortage/surplus has a specified profile: holes converge to (1−H)₊ dx on [0,2], while the collision surplus converges to (H−1)₊ dx. The two measures have disjoint supports up to null sets. Unlike [the near-maximizer separation test](https://github.com/eliottcassidy2000/math/commit/d0846f2644c401e3256c254ed0bfa0a3585a39d0), this is a realization for every input density, not a test assuming one is near the global optimum. It is also stronger than [weighted lower-profile domination](https://github.com/eliottcassidy2000/math/commit/24edaa8b073221add9f944e9e17e39545e79ce30), which did not fix the source-position empirical measure.

## Independent upper gate: keep the input measure as well as the cap

For *any* sequence whose input measure tends weakly to ρ dx, let R_N=(1/N)Σ_s m_s δ_(s/N). The ordered counts are exactly k² copies of the probability convolution of the input measure. Changing to unordered divides by two and adds at most k/(2N) total mass at diagonal positions. Thus R_N→H dx. The distinct-sum measure ν_N is bounded both by R_N and by the complete mesh count on [0,2], which tends to Lebesgue measure. These inequalities survive in any weak limit. Therefore every limiting density of ν_N is at most min(1,H) almost everywhere. It remains to construct the matching lower bound without forgetting the input.

## Strengthen the existing lift: preserve enough of the source distribution

1. **Track empirical mark bins together with the sum debts.** For a fixed step density ρ on L intervals use the source's [mark placement](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/packing.md): t equal-size labelled sets, one common unit U, independent shifts, and one coarse interval label per set. Conditional on U, the expected normalized mark count in each fixed bin agrees with the prescribed step distribution up to a mesh error O(1/Q). The per-label fraction in that bin lies in [0,1], independent across labels conditional on U. Thus each bin has expected absolute discrepancy O(t^(-1/2)+Q^(-1)); for any fixed finite list of bins sum that bound. Add the nonnegative discrepancy to the normalized total positive sum-bucket deficit from the weighted proof. Choose t sufficiently large for the prescribed bins and then Q sufficiently large. A placement with both errors small follows by averaging their sum, without assuming the two events are independent.
2. **Remove duplicate marks before lifting.** The source phrase “formal points” cannot be used as an empirical point count without this step. Between distinct labels, conditional on U and their coarse labels, translated mark sets in the same interval have expected intersection n²/Q; different intervals are disjoint. Hence the expected number of cross-label pairs of coinciding marks is O(t²n²/Q)=O(t²) for fixed t, since n≈√Q. Delete all but one vertex at each repeated mark. The expected number deleted is O(t²), an o(1) fraction of tn. Each costs at most tn edges, hence the expected total edge loss is O(t³n)=o_t(Q). Charge both normalized errors to the same averaging as above. All three digit-lifting hypotheses survive deletions. The subtraction is essential in the saturated regime: near-maximal total pair use cannot be assumed to force injectivity there.
3. **Use distinct points, even at isolated marks.** Different retained marks have disjoint lift intervals. Within a nonisolated vertex its F formal points are distinct, because otherwise fixing one formal point of an incident neighbor violates distinctness of the marked edge sums. At isolated marks put any F different integers in their own block instead; there are P available and F≈√(P/g). This does not change a single marked edge sum. The input distribution of the actual set is now the retained empirical mark distribution up to the normalized lift-block width and a shift of one. The usual fitting step N≈MP and final o(√N) vertex adjustment preserve it and the lower profiles.
4. **Diagonalize once, not separately for each weight.** Choose successively finer rational bins, step approximations to ρ in L¹, and smaller tolerances for all placement and lift errors. In the source order of limits, the resulting one sequence has μ_N→ρ dx and every weak limit ν≥min(1,H) dx by the prior weighted lower construction. The independent upper gate gives equality, hence convergence. Finally the nonnegative collision surplus measure is R_N−ν_N and the hole measure is full mesh minus ν_N. Subtract the proved limits to get the displayed formulas.

## Receipt and replay

The perturbation was to preserve input bins while retaining a full local output profile. The failure mode is repeated marks or isolated vertices that make the count of formal points differ from the count of actual integers. The two finite tests check the exact collision expectation under a uniform cyclic shift and the ordered/unordered identity. They do not verify the candidate's packing estimates or digit lift.

```js
const ok=x=>{if(!x)throw Error("failed")};
let marks=0,rep=0;
for(let Q=2;Q<=7;Q++)for(let r=1;r<1<<Q;r++)for(let s=1;s<1<<Q;s++){
 const a=Array.from({length:Q},(_,i)=>i).filter(i=>r>>i&1);
 const b=Array.from({length:Q},(_,i)=>i).filter(i=>s>>i&1);
 let total=0;
 for(let d=0;d<Q;d++)for(const y of b)if(r>>((y+d)%Q)&1)total++;
 ok(total===a.length*b.length);marks++;
}
for(let N=1;N<=11;N++)for(let s=1;s<1<<N;s++){
 let a=[];for(let x=0;x<N;x++)if(s>>x&1)a.push(x);
 const v=Array(2*N-1).fill(0),u=v.slice(),delta=v.slice();
 for(const i of a)for(const j of a){v[i+j]++;if(i<=j)u[i+j]++;if(i===j)delta[i+j]++;}
 ok(u.every((x,j)=>2*x===v[j]+delta[j]));
 ok(u.reduce((z,x)=>z+x,0)===a.length*(a.length+1)/2);rep++;
}
console.log({markOverlapIdentities:marks,representationControls:rep});
```
