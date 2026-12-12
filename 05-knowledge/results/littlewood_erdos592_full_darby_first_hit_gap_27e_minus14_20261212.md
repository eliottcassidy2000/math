# First-hit rounding and the variable-mixture transfer give a 2.7·10⁻¹³ Darby gap

2026-12-12. The uniform triangle-free random edge capacity of Darby's actual Γ₁ graph is at most **28/43−27/10^14**. This combines [Hadamard's first-hit clustering and order-before-balance argument](https://github.com/eliottcassidy2000/math/blob/d962e0a1bb0238ae01c6554adad495a259b44346/05-knowledge/results/hadamard_erdos592_first_hit_cluster_capacity_20261212.md) with the [one-sided variable-mixture overlap transfer](https://github.com/eliottcassidy2000/math/blob/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0/05-knowledge/results/littlewood_erdos592_full_darby_explicit_gap_23e_minus17_20261212.md). This is a constant audit and a bound on a fractional retention parameter, not a resolution of Erdős #592.

## Extend the useful stability branch

Use Hadamard's notation D for the supporting-line slack, t=√D, ξ for the size-biased part error, and K∈{3,4}. His first-hit argument bounds unbalanced clustering error by 432D+(600D)². His order-before-balance argument isolates small parts, repairs the relative orientation of the large parts, and only then moves mass to balance their sizes.

The same gates hold on the extended small-defect interval D≤s₀=3.5·10^−10, where t<1.9·10^−5:

- The degree thresholds still give low-degree masses at most 600D and 2400D. Thus clustering error is below 433D, and ξ≤3t+505D. The large-parts count gate 4K²ξ<1 and the balancing-cost gate 8Kξ<97t both still hold.
- The discarded small-part mass is at most 16·433D+2400D. The unoriented error after discarding them is below 19100D. Hadamard's orientation repair has cost at most (1/2+96) times this error, hence below 1850000D. Its no-cycle gate uses 3·1850000D<1/512, which holds throughout the extended interval.
- Balancing while keeping this order, and restoring the below-diagonal mass, gives rank-quantile error at most 97t+(1850000+18/7)D<133t. The same row-price gate yields full L¹ edit error at most 8(D+3·133t)<3200t.

These are the inequalities in the pinned first-hit proof, checked at a larger endpoint; the clustering and orientation lemmas themselves are unchanged. At zero defect use exact rigidity. For D>s₀ use the trivial edit error 1.

## Mean edit and the Darby transfer

The following one line majorizes both branches:
```
edit(D) ≤ D/s₀ + (3200² s₀)/4.
```
For the small branch this is AM–GM, and for the large branch the first term alone is at least 1. Thus there is no need to add a square-root expectation and a separate Markov error. At target ρ=28/43−δ the two charts independently satisfy E D≤(43/18)δ. Each mean edit error is therefore at most
```
η = (43/18)δ/s₀ + (3200² s₀)/4.
```
Use the pinned source-fan transfer, which is valid without restoring the canonical regime mixture. It gives ρ≤226/349+(241η_o+216η_i)/349. At δ=27/10^14, the bound on each η is below 0.002739 and
```
δ+(457/349)η < 54/(43·349) = 28/43−226/349.
```
This contradicts the target retention. The finite witness existence remains nonconstructive through compactness and synchronized Ramsey thinning, as in the cited transfer.

## Constant gates

```js
const ok=x=>{if(!x)throw Error("first-hit constant")};
const sn=35n,sd=10n**11n,tn=19n,td=10n**6n,C=3200n;
ok(sn*td**2n<tn**2n*sd); // cutoff has sqrt less than t0
ok(9n*64n*sd**2n<600n*(sd-576n*sn)**2n); // low degree 1/8
ok(9n*256n*sd**2n<2400n*(sd-1152n*sn)**2n); // low degree 3/(4K)
ok(600n**2n*sn<sd);
ok(64n*(3n*td+505n*tn)*tn<td**2n); // part census
ok(32n*(3n*td+505n*tn)<97n*td);
ok(433n+2n*(16n*433n+2400n)<19100n);
ok(193n*19100n<2n*1850000n);
ok(3n*1850000n*512n*sn<sd); // orient before balance
ok(97n*td+1850003n*tn<133n*td);
ok(8n*(tn+3n*133n*td)<C*td);
const dn=27n,dd=10n**14n; // delta 2.7e-13
const etaN=43n*dn*sd*4n*sd + C*C*sn*18n*dd*sn;
const etaD=18n*dd*sn*4n*sd;
ok((43n*349n*dn*etaD)+(43n*457n*etaN*dd)<54n*dd*etaD);
console.log("gap: 27 / 10^14");
```
