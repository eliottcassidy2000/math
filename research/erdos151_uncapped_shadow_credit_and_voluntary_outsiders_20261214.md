# Selective shadows with exact, uncapped contact credit

[Gauss's contact-credit cut](https://github.com/eliottcassidy2000/math/blob/8a1f83d6225be3ac79bbbb68b1d2ec98643c3310/research/erdos151_selective_shadow_contact_credit_20261214.md) uses positive costs by capping the credit at three. The cap can be removed. The key is that **outsiders may be voluntarily discarded**, not merely those forced out by retained isolates. Furthermore the apparent coupling between the chosen isolates and the contact credit cancels exactly.

## Exact bookkeeping and free improvements

Fix a degree-d center v of a graph with maximum degree d, let S=N(v), U=V−N[v], and let I be the link isolates, r=|I|. Write c_z=|N(z)∩S| for an outsider z and C₀=e(S,U)=Σ c_z. Choose retained isolates J⊆I, j=|J| and a discarded set W⊆U that contains their entire exterior shadow. The only eligible newcomers are U−W, so they never see J. Set u=|U−W|, M=d−j, ε=(d−r) mod 2, and Q₀=d(d−2)+r−ε.

The nominal contact budget is Q=Q₀−(d−1)j. Its exact usable replacement is
```
P=e(S−J,U−W)= C₀−Σ_(z∈W)c_z .
```
The equality holds because retaining J leaves it no contact at all to the surviving outsiders. In particular no terms involving J have to be multiplied into the contact credit. Write ℓ=Q−P>=0 and h=2u−Q. The [exact contacted-support test](https://github.com/eliottcassidy2000/math/blob/8a1f83d6225be3ac79bbbb68b1d2ec98643c3310/research/erdos151_selective_shadow_contact_credit_20261214.md) remains valid with this W: its swaps use only surviving outsiders, but maximality is tested in the original host. None of its arguments needs every eligible outsider to be included.

Under failure the simple mate count obeys w>=2u−P, and with x=M−w and q=(d−2)x+min(x,r−j), the simple support count obeys
```
F >= 3u−P−2w−min(q,floor((q+wx)/2)).
```
Test it for every integer w in [max(0,2u−P),min(M,u)] against any valid support ceiling. For fixed J, voluntarily discarding a site z with c_z>=3 cannot hurt this test: 2u−P rises by c_z−2, the term 3u−P rises by c_z−3, and the upper end of the w range can only decrease. Thus one should always discard every site with at least three link contacts in this version of the certificate. No ambient vertex is deleted from the graph; it is merely made ineligible as a newcomer.

## An uncapped closure cut

The [selective-shadow sufficient test](https://github.com/eliottcassidy2000/math/blob/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0/research/erdos151_selective_shadow_cut_20261214.md), with contact credit included, uses h#=h+floor(2ℓ/3) and asks for h#>=1, h#+j>=6. The integer numerator for the second request is exactly
```
3h + 2ℓ + 3j
 = 6|U|−Q₀−2C₀ + (d+2)|J| + Σ_(z∈W)(2c_z−6).
```
This is a maximum-weight closure on the isolate–outsider incidence graph: an isolate is worth d+2, an outsider is worth 2c_z−6, and choosing an isolate implies choosing each member of its exterior shadow. Use source arcs for positive weights, sink arcs for negative weights, and sufficiently large arcs for implications. Positive-weight outsiders may be selected independently, and zero-weight outsiders can also be included without decreasing the score. When r<=5, one cut exactly decides **this sufficient test**: reaching score 18 gives floor(score/3)>=6, and j<=5 implies h#>=1. It need not decide the stronger support test above.

For arbitrary r one can still decide the same sufficient test by enumerating isolate subsets of size at most four, and running a cut with isolate weight d−1 (maximize 3h+2ℓ) after forcing each five-element subset of isolates in turn. For j>=5 the second condition follows from the first. In the small fixed-subset cases, take the forced shadow plus every outsider of nonnegative weight. This gives polynomially many cuts for this sufficient certificate, not for the whole safe-set problem.

## A case missed by the one-shadow-only example

Let d=9,n>=40, and suppose the center has exactly one free neighbor x with exactly one exterior neighbor z. Suppose z has **two**, rather than three, contacts to the eight nonisolated link parents. If a different outsider y has at least four link contacts, keep x and discard both z and y. Here C₀<=57 (the eight nonisolated parents each have at most seven exterior contacts and x has one). Thus at n=40 the usable outsiders satisfy u=28, P<=50, so w>=6 and 3u−P>=34. At w=6,7,8 the support lower bounds are 9,13,18, above the respective exact ceilings 7,9,12. This guarantees a safe ten-set without a condition on any other marks. Alternatively, **two** other outsiders with at least three link contacts each raise the lower w from four to six without worsening the support lower bounds at the surviving widths. The same check applies at larger n because u increases.

Related but distinct: [exact small support ceilings through sixteen](https://github.com/eliottcassidy2000/math/blob/ca40c9d50f3bccdd26435f32739891498fa0c5d6/research/erdos151_support_density_10_to_16_and_clebsch_shell_20261214.md) can replace a generic codegree inequality in the finite test. Unrestricted Erdős #151 and general marked centers remain unresolved.
