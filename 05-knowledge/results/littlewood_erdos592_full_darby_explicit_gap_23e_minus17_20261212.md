# Explicit Darby gap: average the stability estimate without resetting the mixture

2026-12-12. The uniform triangle-free edge-retention capacity of the actual Darby Γ₁ graph is at most
```
28/43 − 23/10^17   =   28/43 − 2.3·10^(−16).
```
This improves the earlier explicit constants but does not estimate the true gap, provide a practical witness size, or decide Erdős #592.

**Pinned inputs.** [Actual nested source fans and joint spreadable reduction](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md); [Euclid's square-root Ferrers edit theorem](https://github.com/eliottcassidy2000/math/blob/0ef00e354d96090b901deb11bae0827b6fddbec5/05-knowledge/results/euclid_erdos592_sharp_sqrt_stability_and_explicit_gap_20261212.md), using its displayed *small-error branch*, not the unified constant; [variable-mixture source-fan estimate](https://github.com/eliottcassidy2000/math/blob/8524015d6d4cf73fd3cbf71e04c57e8327995f58/05-knowledge/results/littlewood_erdos592_role_swap_star_variable_mixtures_226_over_349_20261212.md). The proof below is a transfer of those input lemmas, not an independent proof of Ferrers stability.

## A coupling inequality that works at arbitrary mixture weights

Suppose full graph uniform retention is at least ρ, and apply the synchronized nested-host reduction. Approximate the outer and inner ordinary omission kernels by balanced ordered three/four-tag rules with mean L¹ errors η_o,η_i. Keep the regime weights of those approximants rather than converting them back to the exact-optimum mixture.

Let p be the outer approximant's three-tag weight. Its ordinary spoke retention S(p)=5/8+p/24 is at least ρ−η_o. Its allowed-link retention is L(p)=11/16−25p/432. Denote the omission rate in its allowed source fan by a, and that of the actual shared star, as seen in the inner special row, by b. The outer and inner representations can be coupled on the actual common observed array by conditioning their auxiliary variables on that array; each keeps its own marginal representation. Put d=E[(b−a)_+]. Then
```
ρ ≤ L(p) − d + 2η_o.
```
Indeed, a retained actual link that is not allowed by the outer canonical approximant requires at least one mismatch among its two ordinary spoke bits, of probability at most 2η_o. On the remaining shared links, common retained frequency is at most 1−max(a,b); taking empirical rates in the infinite nested fan proves the inequality. This is one-sided: we need not charge links which were allowed by the outer kernel but already omitted by the selector.

A special inner link is allowed with probability at most
```
1−ρ + 2η_i + E[g_3(b)] ≤ 1−ρ + 2η_i + G(p) + d,
G(p)=E[g_3(a)]=25/96+(125/2592)p.
```
For the first inequality, restore the inner approximant's ordinary spoke omission rate (at most 1−ρ+η_i), then pay at most another η_i to replace the actual ordinary tail bit in the mixed link condition. Conditional on its actual seed the inner special bit can correlate arbitrarily with the ordinary tag. The best possible excess is g_K(b), which fills the top values of the tag's conditional available mass. The pointwise envelope g_K≤g_3 for K=3,4 and the monotone 1-Lipschitz property of g_3 give the displayed upper bound. The short exact computation of G(p) is in the cited variable-mixture note.

The actual mixed link must also retain at least ρ. Add the two inequalities to cancel d:
```
3ρ ≤ 1 + L(p) + G(p) + 2η_o + 2η_i
   = 187/96 − (25/2592)p + 2η_o + 2η_i.
```
Using p≥24(ρ−η_o)−15 gives
```
ρ ≤ 226/349 + (241η_o+216η_i)/349.
```
This proof does not need estimates on how close the regime weights are to 27/43, or a two-edge joint-law approximation.

## Use the tighter small-error branch in expectation

Write e=28/43 and δ=e−ρ. In either ordinary chart the supporting-line slack D has E D≤(43/18)δ by adding the two ordinary marginal inequalities.

For t=sqrt(D)≤3·10^−6, Euclid's square-root proof gives the rank-quantile error at most 4800t and row-unpacking error at most 8(D+3·4800t). Retaining that displayed branch gives an edit bound C t with C=116000. For larger t use the trivial edit bound 1. Take δ=23/10^17 and u=235/10^10. We have E D<u². The affine function C(D+u²)/(2u) dominates the small branch by AM–GM, and already exceeds 1 at the cutoff D=(3·10^−6)². Thus it also dominates the large branch and yields mean errors η_o,η_i<C u, without supposing each seed has small defect.

Substitution in the transfer contradicts ρ=e−δ:
```
e−226/349 = 54/(43·349) > δ + (457/349) C u.
```
All constants are rationally checked below. Compactness produces some finite actual nested diagram with the asserted strict obstruction. This is still a bound on uniform random triangle-free retention, not the ordinal partition relation.

## Constant receipt

```js
const ok=x=>{if(!x)throw Error("Darby gap")};
const dn=23n,dd=10n**17n,un=235n,ud=10n**10n,C=116000n;
ok(43n*dn*ud**2n<18n*dd*un**2n); // expected slack < u²
ok(C*9n*ud>2n*un*10n**12n); // tangent at cutoff (3e-6)² exceeds 1
ok(8n*(14400n*10n**6n+3n)<C*10n**6n); // small-error branch
ok(43n*349n*dn*ud+43n*457n*C*un*dd<54n*dd*ud);
console.log("full Darby explicit gap: 23 / 10^17");
```
