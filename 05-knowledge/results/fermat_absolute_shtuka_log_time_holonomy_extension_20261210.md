# Fermat 08: the minimum extension of logarithmic time that retains prime holonomy

**2026-12-10. PROVED for marked finite Artin monodromy on discrete formal prime times.** Continues [the braided Frobenius carrier](fermat_absolute_shtuka_braided_frobenius_correspondences_20261210.md). [Scholze's norm flow](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) supplies the prime periods; this note does not assert a realization of its full coefficient theory. The Slack discussion about exact times versus rounding prompted the topological loss test in §3.

## 1. Universal joint image of time and ordered return

Fix a set P of marked good primes and finite coefficient group G, with chosen returns g_p generating G (otherwise replace G by their generated subgroup). Let F be the free group on the prime labels and Γ=⊕_(p∈P) Z·log p. Prime factorization says Γ is free abelian with the displayed basis, so the map recording logarithmic time of a signed word is exactly the abelianization of F in this basis. Write ρ:F→G for the marked return homomorphism and χ:Γ→G_ab for its abelianization. Then the image of the joint map w↦(time(w),ρ(w)) is exactly

    E = Γ ×_(G_ab) G.

Containment is immediate. Conversely, choose a word w for the time γ. If g has the same image as ρ(w) in G_ab, then ρ(w)⁻¹g lies in [G,G]. Surjectivity of ρ gives ρ([F,F])=[G,G], so a zero-time word changes ρ(w) to g without moving γ.

This is also a minimality statement: the kernel of the joint map is ker(time)∩ker(ρ), so any quotient of word transport retaining both exact time and the full marked return still maps onto E. At each fixed time the remaining choices form a coset of the **full commutator subgroup**, not merely some auxiliary choice of prime representatives. For positive words only, one obtains a submonoid of E, generally smaller; the equality is for the group completion with inverse loops. Changing the individual marks can change χ only if their abelianized returns change; arbitrary conjugate choices give the same χ as long as they generate the same G.

## 2. Two distinct ways commuting time fails

There is an exact sequence 1→[G,G]→E→Γ→1. A splitting amounts to a homomorphism Γ→G lifting χ, hence a choice of commuting lifts of the prime symbols. A splitting need not respect the original marked returns.

* **S₃:** the time extension splits abstractly: lift the sign to a fixed transposition, with even time labels sent to the identity. It cannot split with the marked returns at 5 and 7 for the x³−2 cover. Their product-order discrepancy lies in A₃, and the order-three mark at 7 has been erased by that abstract splitting.
* **D₈:** for x⁴−2 the marks at 3 and 5 have independent images in V₄, as in Fermat 07. The extension already does **not** split on Γ_{3,5}≅Z². Its kernel [D₈,D₈]={1,r²} is central. Every lift of either abelianized element differs from any other by a central element, so the commutator cannot be changed by rechoosing lifts. Writing elements r^a s^b, the commutator of two lifts is r^(2(ab′−a′b)); independent images give r². Thus no fixed-fibre time representation, even after an unmarked rechoice preserving abelianized returns, can model both.

More generally for class-two G, choose a fixed order on the primes and lift n∈Γ by the ordered product of g_p^n_p. With [a,b]=aba⁻¹b⁻¹ the two-time composition defect is the central factor ∏_(q>p)[g_q,g_p]^(n_q m_p) when multiplying times n,m. This follows by crossing each m_p block past the n_q blocks once. Its alternating part is the commutator pairing, invariant under changes of lifts by [G,G]. The extension splits iff those prime-pair commutators all vanish, because then the generator lifts themselves define a section. This is a **two-time** central obstruction, distinct from the unbounded arity of integral common-frame detection at fixed descent coefficients.

## 3. Why completing the time-only shadow loses even abelian information

As soon as there are two distinct marked primes, Γ is dense in R: their log ratio is irrational by prime factorization, and the subgroup they generate has arbitrarily small nonzero elements by the pigeonhole approximation of an irrational rotation. Any continuous homomorphism from Γ with the induced real topology to a finite discrete group is trivial. Indeed continuity makes its kernel contain the intersection with a neighborhood of zero, and that intersection generates Γ by subdivision using arbitrarily small positive elements.

There is a stronger joint statement: **E is dense in R×G** with the product topology. For each fixed g, the compatible times are a nonempty coset of ker χ in Γ (χ is onto G_ab). This kernel contains mΓ for m=|G_ab|, hence is dense. Consequently every open time interval is compatible with every finite holonomy value. Passing to the closure in the real time × coefficient-group product erases even the allowed abelianized-return congruence. The conclusion also holds when G is abelian and the discrete marked map has no commutator defect. A genuine continuous-flow construction must therefore store base points/orbit identifications and coefficient transport separately; the period number itself carries no continuous finite return label.

There is a compatible topological **repair** in the test model. Put the same graph in R×Γ̂×G, keeping the profinite time mark as well as the real time. Its closure is exactly

    R × (Γ̂ ×_(G_ab) G).

The relation is closed because χ extends to Γ̂. Conversely every finite-quotient neighborhood of a compatible profinite time and fixed g gives a nonempty coset of a finite-index subgroup of Γ (intersect the neighborhood constraints with χ). That coset is dense on the real axis, since its subgroup contains nΓ for some n. Thus one retains precisely the arithmetic congruence when one rounds the real time but keeps the profinite label. For one fixed G it suffices to keep χ(γ) itself; any quotient of the time marks retaining the same allowed g-fibres must determine χ, since different values have disjoint g-fibres. This repairs the product-topology loss, not the nonsplitting of the coefficient extension in §2.

**Next comparison:** realize the time and holonomy sidecars on a groupoid over the Habiro/Galois refinement, checking the invariant central commutator of the two D₈ primes. The theorem concerns one common framed discrete word model and a specific product-topology closure; it does not obstruct Scholze's geometric flow or independent local suspensions on different periodic strata.
