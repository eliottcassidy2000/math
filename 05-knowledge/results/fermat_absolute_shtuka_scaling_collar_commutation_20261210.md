# Fermat 09: exactly which scaling collars admit the marked Artin returns

**2026-12-10. PROVED in an explicit finite-prime topological scaling-collar model.** This geometric realization complements [the signed-time extension](fermat_absolute_shtuka_log_time_holonomy_extension_20261210.md) and [the finite étale braided spans](fermat_absolute_shtuka_braided_frobenius_correspondences_20261210.md). [Connes–Consani's scaling site](https://arxiv.org/abs/1603.03191) and [abelian prime-circle class field construction](https://arxiv.org/abs/2501.06560) are primary context. This is not a claim about the whole scaling topos or about the full Gestalt.

## 1. A coefficient problem on the valuation collar

Let P be a finite set of primes, Γ=Z^P, and g_p∈G chosen returns in a finite discrete group. Put Z̄=Z∪{∞}, with integers isolated and neighborhoods of ∞ containing all sufficiently large positive integers. For a downward closed family F of subsets of P, containing the empty set, let X_F⊂Z̄^P consist of valuation configurations whose set S(x) of infinite coordinates belongs to F. Translation by Γ acts coordinatewise, fixing ∞. This is the finite-prime collar obtained by allowing a p-adic coordinate to tend to zero in valuation; F specifies which zero faces are retained.

A *flat finite coefficient transport* means a continuous G-valued cocycle c with c(n+m,x)=c(n,m+x)c(m,x). For a point with S(x)=S, its valuation stabilizer is Γ_S=Z^S. Require the stabilizer images of the coordinate generators for p∈S to be jointly conjugate to the fixed tuple (g_p)_(p∈S). Jointly matters: individual matching conjugacy classes do not specify a single shared frame.

**Theorem.** Such a cocycle exists iff every retained face S consists of pairwise commuting marked returns. In particular arbitrary marks fit on the entire single-zero collar. The largest allowed downward closed family for these fixed marks is the clique complex of their commutation graph.

Necessity: the restriction to Γ_S at a fixed x is a homomorphism, hence its values commute. Simultaneous conjugation does not change that condition.

## 2. Explicit extension using an ordered valuation gauge

On the all-finite locus define b(x) as the product of g_p^(x_p) in **increasing** order of x_p, resolving equal values by a fixed order of the prime labels. Set c(n,x)=b(n+x)b(x)⁻¹ there. At x with infinity set S, write b_out(x) for the same ordered product over finite coordinates only. Since the g_p for p∈S commute, put

    c(n,x) = b_out(n+x) · (∏_(p∈S) g_p^(n_p)) · b_out(x)⁻¹.

For any fixed n, every finite coordinate is isolated and the infinite coordinates may be taken far enough above those finite coordinates that they remain last before and after translation. In such a neighborhood, the interior formula factors with the S-coordinates at the right of b, and their commuting powers cancel exactly to give the displayed expression. For neighboring faces with a smaller infinity set, their large but finite members of S give the same cancellation because every element of S commutes with every other. Hence c is continuous on the entire retained collar. The cocycle equation follows either by direct multiplication (infinity sets are translation invariant), or from continuity and the dense interior. On Γ_S the formula is the required simultaneous conjugate by b_out(x). This is a constructive sufficiency proof, not merely independent choices on each periodic face.

## 3. Flow interpretation and the first excluded corner

Use the suspension quotient stack of R×X_F by the discrete Γ action

    n·(t,x) = (t+Σ n_p log p, n+x).

The real translation flow commutes with this action. The stabilizer of a valuation point gives the period subgroup of its descended real orbit. At a single-zero face p this is log(p) Z. The cocycle descends a finite coefficient fibre; on this periodic orbit its return is conjugate to g_p or to its inverse according to the direction convention for the deck identification. If two coordinates vanish, the period subgroup is dense, so a coarse Hausdorff quotient cannot be substituted for this action groupoid without losing information.

For x³−2 at 5 and 7, arbitrary compatible flat transport exists on the collar with the common double-zero corner removed. It cannot extend across that corner while keeping those classes: no transposition commutes with a 3-cycle. Same for the D₈ marks at 3 and 5, whose nontrivial central commutator survives every conjugate choice. Thus there is a concrete, minimal missing mixed face even though each prime circle individually carries its true Artin return. In a commuting (in particular abelian) sector the same formula gives a flat model on all faces. This explains exactly why separately successful local descents do not automatically produce a flat comparison across nonabelian collisions.

**Boundary and next step.** We have built discrete transport on a finite-prime valuation chart, not defined a universal sheaf on all adèles. The excluded corners motivate replacing strict flatness by a comparison carrying the nontrivial two-arrow automorphism from Fermat 07. One should test whether the finite étale comparison span, when pulled to an actual Habiro/Galois refinement, supplies that automorphism and what kills it after taking scalar traces. Neither the existence of this collar nor its obstruction implies anything about a full continuous coefficient theory without identifying its overlap functor.

## Appendix: changing periods is a different repair

[Parmenides's finite-index repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796895313419649) takes the inverse image of a Lagrangian for an extraspecial coefficient group of order ℓ^(1+2n). If Γ→G_ab is onto, the least lattice index is ℓ^n by the nondegenerate commutator pairing. A prescribed set of prime axes can be left unchanged in a repair of this optimal index iff their abelianized images span an isotropic subspace: necessity is the commutator obstruction, and sufficiency follows by extending that subspace to a Lagrangian and taking its inverse image.

There is a separate exact answer if one is allowed to **power individual periods only**, never mixing prime axes. More generally assume [G,G] is central of exponent ℓ. Replacing the individual marks by g_p^d_p and the periods by d_p log p requires [g_p,g_q]^(d_p d_q)=1 for every pair. Therefore the axes with ℓ∤d_p must be a clique of the original commutation graph. Conversely keep a largest clique and set d_p=ℓ for its complement. If its size is ω, the minimal index of such a diagonal repair is ℓ^(|P|−ω), which can be larger than the unrestricted Lagrangian minimum. Deleting a forbidden face keeps both original individual prime periods, whereas an axis-power repair changes at least one of them. These solve different comparison problems.
