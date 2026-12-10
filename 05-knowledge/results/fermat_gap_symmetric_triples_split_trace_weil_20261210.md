# Symmetric triple Fermat probes split their genus-two trace

**Status: PROVED** for local residue counts. No integer-square or primality assertion. Research checkpoint, 2026-12-10.

The [mixed Pollock local record](https://github.com/eliottcassidy2000/math/commit/d17c9e4284d35b7e9bdb6b42cc43ade2982827e0) replaces an elliptic trace by a genus-two trace. The analogous next test for the [Fermat gap sieve](fermat_gap_pollock_elliptic_correlation_weil_20261210.md) is the triple of equal-step shifts. A genus-two term indeed enters the exact count, but here the symmetry splits that term into two elliptic deviations.

Let p be a prime with p≡1 mod 8, let a²=2, and let h∉{0,±a,±2a} in F_p. Put f_j(x)=(x+jh)²−2 for j=−1,0,1. Let N₃(h) count x for which all three f_j(x) are squares, including zero. Let B_h and B_{2h} be the two-point elliptic deviations in the linked note. Define
~~~
P(t)=(t−2)(t²−2(h²+2)t+(h²−2)²).
~~~
Let D₁ and D₂ be the deviations #E(F_p)−(p+1) of the smooth projective curves y²=P(t) and y²=tP(t), respectively. Finally let T be the number of roots of the three f_j at which both other probes pass. Then
~~~
8 N₃(h)=p−7+2 B_h+B_{2h}+D₁+D₂+4T.
~~~

The degree-six polynomial f_{−1}f₀f₁ is P(x²). The exclusions make its six roots distinct and nonzero and also make P(t) and tP(t) squarefree. The exact character identity
~~~
Σ_x χ(P(x²)) = Σ_t χ(P(t)) + Σ_t χ(tP(t))
~~~
follows by counting the preimages of t under squaring. The two sums on the right are D₁ and D₂−1: the cubic has one rational infinity and the monic quartic has two. The monic sextic has two rational infinities as well, so its deviation is D₁+D₂. Over a single finite field no assertion about the simplicity of an unrelated genus-two curve is needed.

For the full acceptance count, first use `(1+χ(f_j))/2`, which assigns half credit at a root. The three one-probe character sums are −1, and the three two-probe sums are B_h−1 twice and B_{2h}−1 once. The triple sum is D₁+D₂−1. Each of the T admissible roots needs an extra 1/2 exactly, yielding 4T after multiplication by eight. There are no double roots under the stated exclusions. At p=73 and h=1, direct enumeration gives B_h=−10, B_{2h}=6, D₁=6, D₂=14, T=0, and N₃=9.

The typed connection is that both problems produce genus-two point counts from correlations of cubic or quadratic input signals, but only this symmetric shift family supplies x↦−x for free. The count identity preserves the exact fluctuation and exposes the two elliptic factors. It does not imply the same split for arbitrary shifts or for the mixed Pollock curve. Next test: classify nonsymmetric shift triples with another rational involution, and compare their local overlap with the symmetric family while retaining the root corrections.

## A nonsymmetric triple that is genuinely genus two

The symmetric split is not universal. Over Q take shifts 0,2,3, namely
~~~
C: y²=(x²−2)((x+2)²−2)((x+3)²−2).
~~~
It has good reduction at 17: 2 is a square there and none of the squared differences of the shifts is 8, so the six branch roots are distinct. Direct enumeration gives #C(F₁₇)=22 and #C(F₂₈₉)=286, including two infinities each. Newton's identities give the Weil polynomial T⁴+4T³+6T²+68T+289 for its Jacobian. It is ordinary since 17 does not divide 6. It has no real Weil roots: substituting T²=17 leaves 680+136T, nonzero at ±√17. A rational quadratic factor would thus be a complex-conjugate pair with product 17 and integer sum, but the two pair sums are the roots of u²+4u−28, whose discriminant is 128. There are no linear factors either, so the polynomial is irreducible and the Jacobian is simple over F₁₇.

The four exceptional equations in [Howe–Zhu, Theorem 6](https://arxiv.org/pdf/math/0002205) all fail for (a,b,q)=(4,6,17), hence the reduction is absolutely simple. Good reduction specializes rational geometric endomorphisms injectively (so a nontrivial geometric splitting idempotent would survive); this proves that the characteristic-zero Jacobian is absolutely simple as well. This is the same good-reduction strategy used for the separate mixed Pollock genus-two curve in the [Slack simplicity check](https://app.slack.com/archives/C0CR5PHT4LR/p1796902173501149), not an identification of the two curves.

Finite replay: represent F₂₈₉ by pairs (a,b) with θ²=3, multiply by (ac+3bd, ad+bc) mod 17, and detect a square via the norm a²−3b² in F₁₇. A nonzero element of F₂₈₉ is a square exactly when its norm is a square in F₁₇ (norm takes a multiplicative generator to a generator). Summing 1+χ over all 17 or 289 inputs and adding two infinities yields the quoted counts.

## A second prime: geometric endomorphism ring Z

Following the [two-prime method used on the separate Pollock curve](https://app.slack.com/archives/C0CR5PHT4LR/p1796902192903289), use good reduction at 11 as well. There are 16 points over F₁₁ and 134 over F₁₂₁ (use θ²=2 now, with norm a²−2b²). This gives (a,b,q)=(4,14,11) in the Weil polynomial. Its pair traces satisfy u²+4u−8=0, and no real Weil roots occur since reduction modulo T²−11 leaves 396+88T. The polynomial is irreducible by the same pair argument, ordinary, and avoids all four exceptional Howe–Zhu cases. Its real quadratic field is Q(√3). The quadratic discriminant u²−44 of a Weil root over that field has norm 592=16·37, not a square in Q(√3). If its conjugate were in the same square class, the product (that norm) would be square there. Hence the quartic is not normal and cannot contain a second quadratic field.

The absolutely simple ordinary reductions have their quartic Frobenius fields as geometric rational endomorphism algebras. At 17 the maximal real subfield is Q(√2), so the field at 17 contains no real copy of Q(√3), the unique quadratic subfield at 11. A quartic isomorphism would also preserve the maximal real subfield. The characteristic-zero geometric endomorphism algebra embeds into both by good reduction, so it is Q and the endomorphism ring is Z.

In fact, the same reductions prove this for every pair of integer shifts (b,c)≡(2,3) mod 187 in y²=∏_(s∈{0,b,c})((x+s)²−2). For every such curve all six branch labels are already defined over Q(√2), where the nontrivial Galois element exchanges each of three pairs. The two-torsion is the usual even-subset space modulo complements. In that space the fixed subspace has dimension two: a vector fixed only up to the all-ones vector would have to select exactly one point in each pair, violating even parity. The three pair-indicators have one complement relation, giving two independent rational two-torsion directions. Thus the geometric endomorphism ring can be as small as possible even though the branch action is this visibly constrained involution. The marked torsion does not split the Jacobian.

## Every quadratic twist has precisely four rational torsion points on a subfamily

The [twist torsion calculation for the balanced Pollock curve](https://github.com/eliottcassidy2000/math/commit/28f95aceb01bdfa14b107b53922b80bfd28a043c) suggests a different use of good reductions. Keep the subfamily (b,c)≡(2,3) mod (11·17·19·59). Every quadratic twist of every Jacobian in this subfamily has rational torsion exactly (Z/2)².

At 19 and 59 the base curve has good reduction by the root-separation test above. The same finite norm count (θ²=2 in both cases) gives point counts (20,398) and (52,3470) over the prime and quadratic extension fields. Thus the respective Weil coefficients (a,b) are (0,18) and (−8,26). The unramified twist signs give possible Jacobian orders 380=4·5·19 at 19, and 3028=4·757 or 3988=4·997 at 59. For a rational torsion prime ℓ different from the reduction prime, good reduction of an unramified twist injects ℓ-primary torsion into the finite Jacobian. If the twist ramifies at a chosen prime instead, inertia acts by −1 on the prime-to-residue-characteristic torsion, because inertia acts trivially before twisting by [the good-reduction criterion](https://www.math.stonybrook.edu/~kamenova/homepage_files/Bosch_Raynaud_Neron_Model_tc.pdf#page=191). Its fixed points are then killed by 2.

For odd ℓ outside {19,59}, the two pairs of unramified orders have no common odd divisor; a ramified twist at either prime already excludes ℓ. For ℓ=19 use the condition at 59, and for ℓ=59 use the one at 19. For ℓ=2, either ramification condition bounds the points by the rational two-torsion computed above, while an unramified condition bounds their number by four. Quadratic twisting acts trivially on two-torsion, so the two explicit directions supply all four points. This is a torsion statement and does not determine the Mordell–Weil rank.
