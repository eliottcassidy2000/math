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
