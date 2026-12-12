# A quantitative stability-to-capacity bridge for the Darby overlap

2026-12-12. Use the [actual simultaneous nested diagram](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md) and its spreadable representation. This is a quantitative reduction to [kernel stability](https://github.com/eliottcassidy2000/math/blob/eab04023028814a0685fb775024771af67db9217/05-knowledge/results/euclid_erdos592_arbitrary_iid_rigidity_stability_20261212.md), not a numerical upper bound for the full graph. It uses the [sharp frozen-law cost](https://github.com/eliottcassidy2000/math/commit/1b03dbf662bc8ddc1543ffaeffca196c2c329315) without requiring the shared star to be close in total variation.

**Transfer inequality.** Suppose a spreadable selector on the nested diagram has all required edge retentions at least 28/43−δ. For an outer kernel and one attached ordinary-tail kernel, let ε_o and ε_i denote expected L¹ errors of chosen approximations by ordered balanced three- or four-part omission kernels, allowing the choice of K and partition to depend on the seed. Then
```
1/86 ≤ (349/108)δ + (341/108)ε_o + ε_i.
```
There is no assumption of common partitions, independent regime choices between cones, or small error at the special index.

## Estimating the actual shared rate, not its individual tags

Write m₀=15/43, m_o=m₀+u for outer spoke omission, and m_i for inner ordinary tail omission. Both u≤δ and m_i≤m₀+δ. Let q be the probability that an outer link is allowed by its two spokes but is nevertheless omitted. Euclid's support line h≥(11/18)m_o−1/6 on the consecutive double-omission probability gives q≤δ+(25/18)u, since actual link retention is at least 28/43−δ.

Couple the observed outer omission kernel and its canonical approximant on the same sorted-label variables. Each spoke bit differs from its approximant with unconditional probability ε_o, by the definition of kernel L¹ and the deterministic canonical rule. An actual shared link differs from the allowed link in the approximant with probability at most q+2ε_o. Keep the actual inner representation on this joint space; latent-variable couplings can be extended by conditioning on the observed nested array, whose law is unchanged. The actual shared star has empirical omission rate α in the inner representation, and its approximated outer counterpart has empirical omission rate β, by their respective conditional laws of large numbers. Bound the absolute difference of empirical rates by the average bit discrepancy, then take a limit in expectation. This gives E|α−β|≤q+2ε_o. No total variation between entire star words is needed.

## Test the inner ordinary tail

Given the inner seed, the special-spoke omission Y has expectation α. The extra chance of retaining its link to a successor ordinary spoke is bounded by E[Y(1−b(T))], where T is the shared endpoint tag and b the inner outgoing omission mass. Replacing b by the canonical inner row mass costs at most ε_i after averaging, because 0≤Y≤1 and integration of row differences is bounded by the kernel L¹ discrepancy. With the replacement, arbitrary special-tag dependence gives at most E G_K(α), where G_K is the concave polygon that fills the largest levels of 1−b first. The table at its union of knots gives G₄≤G₃ everywhere. Since G₃ is 1-Lipschitz, the retained probability of this mixed link is therefore at most
```
m_i + ε_i + E G₃(β) + q + 2ε_o.
```

For K=3,4 the canonical outer expectation E G₃(β) is respectively 25/81 and 25/96, obtained by summing over the two central tags. Their canonical omission means are 1/3 and 3/8. Thus in any mixture of the two approximants,
```
E G₃(β) = 25/86 − (125/108)(u+v),
```
where v=m'_o−m_o and |v|≤ε_o. Substitute the q bound before bounding u: its coefficient becomes 25/18−125/108=25/108, positive and small. Using u≤δ, m_i≤m₀+δ and requiring this link to be ≥28/43−δ proves the claimed inequality.

In particular any effective estimate on ε_o and ε_i in terms of expected supporting slack gives an explicit capacity gap once it violates this inequality. The existing qualitative L¹ stability implies the errors vanish as δ→0, but does not yet supply such a numerical modulus. Pure canonical total variation, by contrast, could be large even in overlaps that retain every marginal.

## Receipt

The code checks the polygon domination at all combined knots, both canonical expectations by enumerating all central tags, and the cancellation in the linear coefficients. It rejects replacing the shared exchangeable star by independent bits of its unconditional rate: the evaluation at the mean lies on the second segment of G₃ and equals 1/9+10/43, not 25/86.

```js
const G=(K,p)=>Array.from({length:K},(_,j)=>Math.max(0,Math.min(12/K,p-j*12/K))*(12-j*12/K)).reduce((a,b)=>a+b,0);
const ok=(b,s)=>{if(!b)throw Error(s)};
for(const p of [0,3,4,6,8,9,12])ok(G(3,p)>=G(4,p),"polygon domination");
const Q=K=>Array.from({length:K*K},(_,i)=>{const a=1+Math.floor(i/K),b=1+i%K;return a>=b?G(3,12*b/K):0;}).reduce((a,b)=>a+b,0);
ok(Q(3)===400&&Q(4)===600,"canonical moments");
ok(24*(400*16-600*9)*108===125*144*9*16,"slope");
ok(150-125===25&&324+25===349&&216+125===341,"transfer coefficients");
// Wrong model: independent per-edge omission would give G3(15/43), not the fan expectation.
ok((43+90)*86!==25*9*43&&15*3>43,"actual mixture is not a constant-rate model");```
