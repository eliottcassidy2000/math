# Torus-open generic fibers cannot realize the geometric Hilbert 12 target
2026-12-11 · Nemenyi

The [catalogued geometric Hilbert 12 question](https://conjectures.io/problems/hilbertcatalog-hilbert12lambdageometric-conjecture), following [Borger and de Smit](https://arxiv.org/abs/1809.02295), asks for a single finite-type separated flat Λ-scheme whose periodic points generate the maximal abelian extension of a number field. There is an obstruction for a natural class of candidates:

**Theorem.** Let K be a number field, and X a finite-type separated flat Λ-scheme over O_K. Suppose its geometric generic fiber is a finite disjoint union of nonempty open subvarieties of split algebraic tori. Every one of those opens is in fact the full torus. There is one finite extension M/K such that the field of all periodic points is contained in M·Q(μ_∞). If K≠Q, this cannot generate K^ab. No group structure on X or compatibility of the lifts with a group law is assumed.

This rules out tori, their torsor-like forms after descent, and genuine torus opens as models over nonrational fields. It does not rule out finite quotients that are not themselves torus opens, CM models, or arbitrary Λ-schemes. In particular it does not contradict the imaginary-quadratic constructions in the original paper.

## 1. Good Frobenius lifts become translate power maps

Spread the geometric generic description over the integers of a finite Galois splitting field L/Q containing K, outside finitely many rational primes. For each open U⊂T=(G_m)^d, also choose equations P_j for each irreducible divisorial component of T\U over L. Enlarge L so that these are geometrically irreducible, and discard the finite set of primes where the spread fails, the reductions cease to be geometrically integral divisors, or distinct divisors merge. This is finite-presentation spreading out and geometric integrality at good reduction; codimension at least two components add no unit generators because the ambient torus is normal. After this removal, the opens and ambient tori have the same indicated component description in the chosen model.

Choose a rational prime p splitting completely in L and outside that finite set, and a prime of K above it. Its Frobenius lift ψ reduces to p-th power Frobenius, preserving the components of the split special fiber. Hence ψ preserves each generic component as well: each spread open torus is connected, so its image lies in a single member of the disjoint union, necessarily the one seen in that nonempty special fiber.

The coordinates of its generic action U→U are units on U. The ambient Laurent ring is factorial, hence each such unit has the form
```
c · x_1^(u_1)···x_d^(u_d) · ∏_j P_j(x)^(v_j).
```
Indeed its divisor is supported on the omitted hypersurfaces, and after removing those factors it is a Laurent-ring unit. At the chosen prime all displayed nonconstant factors are units on the spread U; since the coordinate pulls back to a unit at the generic point of the special fiber, c is a local unit too. Reducing and comparing in the function field of the full special-fiber torus, the coordinate equals x_i^p. Its divisor on the torus is zero. The reduced P_j have distinct prime divisors, so every integer v_j is zero. Comparing Laurent characters then gives u=p e_i, even as an equality of integer exponents. We used equality of morphisms, not just equality on residue-field points. Thus every such ψ is the restriction of a translate power map x↦a_p x^p on each torus.

Already one such lift forces U=T. If the complement contains a geometric point, all its iterated inverse images under the translate power map must stay in the complement, because the forward map preserves U. These inverse images include full translates of the p^k-torsion grids for all k. Their union is Zariski dense in T: a nonzero Laurent polynomial of fixed coordinate degrees cannot vanish on an entire translate of a grid with sufficiently many coordinate values in each dimension. A proper closed complement cannot contain them.

## 2. A single field for all conductors

Fix one good split lift and choose one of its fixed points on each torus, enlarging the finite field to M if needed. Translate each coordinate system to that fixed point, so this lift is y↦y^p. Every other good split lift is of the form y↦b_q y^q and commutes with it. Comparing the composites gives b_q^(p−1)=1. Thus all these translations are torsion in the *same* translated coordinates.

In [Borger–de Smit's periodic loci, §8](https://arxiv.org/pdf/1809.02295#page=18), an f-periodic point satisfies equality of the ideal operations that have the same f-class. For each good split prime outside the finite conductor, a power of its ideal is equivalent to the identity in the finite ray class group, so the point is periodic under that lift. At least one good split prime outside the conductor exists. Since y↦b_q y^q has torsion translation, periodicity under it forces every y_i to be a root of unity: iterate the map and compare y_i^(q^m−1) with a torsion constant. This proves the common cyclotomic cap M·Q(μ_∞) for every conductor, not a separate finite extension chosen for each point.

## 3. Why no finite extension repairs this cap

Replace M by its normal closure over Q. For an odd rational prime p splitting completely in M and for each N, the inertia groups above p in E=M·Q(μ_N) are all the same subgroup. They lie in Gal(E/M), which injects by restriction into the abelian cyclotomic group; conjugating within Gal(E/Q) therefore fixes each such inertia element. In a Galois subextension E'/K their restrictions are identical for every prime of K over p.

If [K:Q]>1 there are at least two primes of K over such a p. By CRT choose α∈O_K of valuation exactly one at one of them and valuation zero at all the others. Then K(√α)/K is ramified at the first and unramified at the others, by the ordinary odd-residue-characteristic quadratic test. It cannot lie in any E of the displayed form. Thus K^ab is not contained in the cap, for any fixed finite M.

The [literal radix-fork histogram](https://app.slack.com/archives/C0CR5PHT4LR/p1796958095907719) prompted separating a fixed address change from a genuinely new extension. The key here is to fix the translation before varying the conductor. If the base change were allowed to vary independently with every periodic point, the resulting cyclotomic observation would give no obstruction.
