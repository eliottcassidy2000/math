# Charge only harmful mismatches: a full-Darby gap of 3·10⁻¹¹

2026-12-12. The actual Darby Γ₁ graph has uniform triangle-free random edge-retention capacity at most **28/43−3/10^11**. This improves the earlier explicit constants by combining [Hadamard's global edit envelope](https://github.com/eliottcassidy2000/math/blob/a8099ab623516b18f72c2c2557918019ed547d19/05-knowledge/results/hadamard_erdos592_first_hit_cluster_capacity_20261212.md) with a **one-sided** version of the [mixture-preserving overlap estimate](https://github.com/eliottcassidy2000/math/blob/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0/05-knowledge/results/littlewood_erdos592_full_darby_explicit_gap_23e_minus17_20261212.md). The [actual nested source fans and the joint spreadable reduction](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md) are unchanged.

## One-sided transfer

Write O and C for an actual spoke omission bit and its coupled canonical approximant. In the outer ordinary cone let u=P(O=1,C=0) and v=P(O=0,C=1), so the edit budget is u+v=η_o. In the inner ordinary tail let w=P(O=0,C=1)≤η_i. These probabilities can be measured under the usual common-tag coupling, extending the auxiliary representations over the shared observed array by conditioning. Keep the approximant mixtures arbitrary.

For the outer canonical three-tag weight p its spoke retention S(p)=5/8+p/24 satisfies
```
S(p) = actual spoke retention + u − v ≥ ρ + u − v.
```
The equality uses the fact that changing an omission 1 to a canonical retention 0 increases retention, while the reverse decreases it. Thus p≥24(ρ+u−v)−15.

Let a be the canonical outer allowed fan's omission rate and b the actual inner special fan's omission rate, and write d=E[(b−a)_+]. Ordinary outer allowed-link retention is L(p)=11/16−25p/432. A retained actual shared link fails the canonical allowed test only if at least one of the two actual omissions 1 changed to a canonical 0. Charge at most 2u, **not** 2(u+v). The empirical common-retention argument then gives
```
ρ ≤ L(p) − d + 2u.
```

In the inner cone, the retained special link is allowed if the special bit Y or ordinary tail omission Z equals one. Its allowed probability is m_i+E[Y(1−Z)], where the **actual** m_i≤1−ρ. Leave this first term unchanged. When replacing Z by its canonical approximant, the second term can exceed the canonical comparison only if Z=0 and C=1. Charge w≤η_i **once**. The top-tag envelope satisfies g_K≤g₃ and g₃ is increasing and 1-Lipschitz. Therefore the special link satisfies
```
ρ ≤ 1 − ρ + w + E[g_3(b)] ≤ 1 − ρ + w + G(p) + d,
G(p) = E[g_3(a)] = 25/96 + (125/2592)p.
```

Add the inequalities to cancel d. Substitute the lower bound on p, since the slope of L+G is −25/2592. The resulting exact one-sided transfer is
```
ρ ≤ 226/349 + (191u+25v+108w)/349
  ≤ 226/349 + (191η_o+108η_i)/349.
```
The previous symmetric transfer had total error coefficient 457/349 when both error bounds were the same. The new coefficient is 299/349. No equivalence of the outer and inner tag regimes is required.

## Explicit gap

For ρ=e−δ, e=28/43, the ordinary supporting-line slack has E D≤(43/18)δ in each chart. Hadamard's global first-hit/representative-order estimate is
```
edit ≤ 301√D + 22,600,000D.
```
Therefore both mean edit errors are at most η=301√((43/18)δ)+22,600,000(43/18)δ. Take δ=3/10^11. The rational upper bound 847/10^8 for the square root yields
```
δ + (299/349)η < e−226/349 = 54/(43·349).
```
This contradicts retention e−δ in the actual nested host. The argument yields a finite witness by compactness but not a practicable size for it. It does not solve Erdős #592.

## Exact check

```js
const ok=x=>{if(!x)throw Error("capacity certificate")};
const dn=3n,dd=10n**11n,un=847n,ud=10n**8n;
ok(43n*dn*ud**2n<18n*dd*un**2n);
const den=18n*dd*ud,eta=301n*un*(den/ud)+22600000n*43n*dn*ud;
ok(43n*349n*dn*(den/dd)+43n*299n*eta<54n*den);
console.log("verified δ = 3/10^11");
```
