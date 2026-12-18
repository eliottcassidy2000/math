# From the Laurent sphere to the five Platonic trace ranks

The [two-pole Laurent transfer](./exponential-integral-laurent-two-pole-local-trace.md), based on [Long–Le Blanc's short proof shared in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797624074596899), uses the trace on one inverse cluster over infinity. The [dihedral endpoint theorem](./exponential-integral-laurent-dihedral-fiber-rank.md) kept the marked turn but had only the two Laurent poles. Here the number of poles increases. For the sphere quotient by a Platonic rotation group with the vertices as the pole fiber, the numbers of surviving nonconstant primitive directions are exactly

    tetrahedron 2, cube 4, octahedron 10, icosahedron 16, dodecahedron 0.

The actual pole count is not enough. For example the cube and octahedron have the same rotation group but different stabilizers. The icosahedron and dodecahedron share their rotation group too, yet the first has sixteen visible directions and the second has none in this strict pole window.

## 1. Rational transfer, including more than two poles

Let q be any nonconstant rational function with algebraic coefficients on P¹, and let A be rational with all poles above infinity for q, with pole order strictly less than that of q at each pole. Consider compact paths with algebraic endpoints off the poles. Put F(z)=Σ∫ exp(zq)dA, allowing distinct rational q and A in the bank. Impose, for each pair and each pole P of its phase,

    Res_P(q^m dA)=0 for all m≥0.

Then the Laurent transfer theorem still holds: at any nonzero algebraic ξ a vanishing algebraic linear combination of F(ξ) and distinct algebraic-rate exponentials implies the corresponding integral bank is the zero entire function and the exponential coefficients are zero.

Here are the details needed beyond the Laurent argument. A residue-free rational differential on P¹ has a rational primitive by partial fractions. Choose coordinates in which none of the poles or endpoints is infinity. The pole orders in q^m dA are O(m); the partial-fraction coefficients are calculated by truncated Taylor expansions at each fixed pole. Their conjugate sizes are exponential (use fixed small circles around each pole). To bound denominators, clear the fixed algebraic coefficients, pole differences and their inverses, and endpoint differences and their inverses once. The Taylor expansions of the fixed reciprocal factors use integer binomial coefficients; up to order O(m) they introduce at most an exponential power of the clearing integer, including multiplication into q^m. Termwise integration introduces only divisors ≤C(m+1), so the least common multiple of those integers times the exponential clearing integer handles all coefficients through m. Endpoint evaluations are algebraic with exponential bounds. D-finiteness follows by writing the endpoint primitive of the rational function dA/(1−wq) in partial fractions over an algebraic extension of Qbar(w); it consists of algebraic terms and algebraic multiples of logarithms of algebraic functions. Thus F is an E-function as in the Laurent proof.

Use [Beukers' division proposition](https://annals.math.princeton.edu/2006/163-1/p08) and the Fuchsian G-function theorem exactly as before. The connected lift of a common target star replaces each contour because all path moments have rational primitives. At finite target t no branch approaches any pole of A. On the common normalization, above a pole of t of order m each pulled-back A has pole order <m, so the jump equation dh+ξh dt=constant·dA_sum forbids poles at finite points and forces vanishing above infinity. Compactness kills the jump. The remaining simple exponential poles give the same residue test as in the Laurent theorem. Nothing in this step limits the number of poles.

At a pole, the residue condition is equivalent to constancy of the trace of A on the *local* inverse cluster for t large. Indeed the trace has no positive powers of t under the strict pole bound. Changing variables in the residue gives Res_(t=∞) t^m d(trace A), which extracts the t^(-m) coefficient up to the nonzero factor m for m≥1. Requiring just the sum over all poles would give no such condition.

## 2. Exact stabilizer formula

Let G be a finite subgroup of the algebraic Möbius group. Take q to be a quotient map P¹→P¹/G, with a chosen orbit G/H as its pole fiber. The stabilizer H is cyclic of order e, the local ramification index. All poles of q have order e. The strict primitive window, modulo constants, is

    W = H⁰(P¹,O((e−1) Σ_{P∈G/H} P))/Qbar.

The admissible subspace V of W is exactly the space annihilated by every average e_(gHg⁻¹). At the named pole, the inverse branches differ by H, so the average gives the local trace up to e. A rational function constant on that germ is constant everywhere. Passing modulo constants and retaining *all* conjugate stabilizers proves the claim.

The principal part at one pole carries the e−1 nontrivial characters of H, each once: diagonalize the cyclic action on a local coordinate and use its inverse powers from 1 through e−1. On P¹ every collection of principal parts is achieved by a rational function modulo constants. Hence W is Ind_H^G(regular_H−1). An irreducible G-space U occurs with multiplicity dim(U)−dim(U^H). Intersecting the kernels of all conjugate averages kills its full isotypic contribution if U^H≠0, because that intersection in U is a proper G-invariant subspace. If U^H=0 it retains all dim(U) copies. Consequently

    dim V = Σ_{irreducible U : U^H=0} dim(U)².

This is the complement of the irreducible support of the permutation module on G/H, counted with the square weights of the regular representation. Merely checking one H-average would overcount, and checking just the global G-average would overcount further.

### Named comparisons in a regular fiber

If b is over a regular algebraic value, the integral bank on (b,g(b)) with A ranging over V has rank rank_V(g*−I), including at every nonzero algebraic parameter. Path moments commute with pullback modulo constants. Thus the condition for a zero bank at this single fiber is that the difference A∘g−A be constant: on a terminal star edge of the regular value the pushed density is its derivative in the corresponding inverse coordinate, and a zero Cauchy transform forces a zero jump. This argument also works simultaneously at finitely many distinct regular values, by a separate leaf for each. Choosing a generator of the vertex stabilizer as the marked move gives rank dim V, since each retained U has no stabilizer-fixed vector. This shows the ranks below are all attained as actual integral comparisons, not just upper bounds on rational primitives.

## 3. The five vertex choices

Use the rotational groups with algebraic coordinates after stereographic projection. Here 'standard' for S₄ is the 3-dimensional permutation module on four letters minus constants, and '2-dimensional' means the nontrivial standard module from the quotient S₄→S₃. Character data for A₅ use the [GAP Atlas table](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbltoc/data/A5.html).

| Solid | Group | Vertex stabilizer | Irreducibles with no fixed vector | Rank |
|---|---|---|---|---:|
| Tetrahedron | A₄ | order 3 | the two nontrivial characters of A₄/V₄ | 2 |
| Cube | S₄ | order 3 | the 2-dimensional module from S₃ | 4 |
| Octahedron | S₄ | order 4 | sign and the 3-dimensional standard module | 10 |
| Icosahedron | A₅ | order 5 | the 4-dimensional module on five letters minus constants | 16 |
| Dodecahedron | A₅ | order 3 | none | 0 |

For A₄ a 3-cycle fixes one vector in the standard 3-space but none in the two nontrivial characters. For S₄ on a 3-cycle the sign is trivial, the standard and its sign twist each fix one vector, and the 2-space has eigenvalues ζ₃ and ζ₃². On a 4-cycle the standard eigenvalues are i,−1,−i; sign is −1; the sign twist and the 2-space do have a fixed vector. For A₅ the fixed dimensions on cyclic order 5 for the irreducible dimensions (1,3,3,4,5) are (1,1,1,0,1); on cyclic order 3 they are (1,1,1,2,1), by cyclic averaging of character values. The dodecahedral zero is thus an actual rank obstruction inside the stated strict window, not an assertion of failure for all dodecahedral exponential-integral models.

For a dihedral group with its pole orbit at the two rotation tips, H is the rotation group. The quotient permutation module has just two characters in its support, and the dimension becomes |G|−2=2(d−1). This recovers the old Laurent rank. The passage to Platonic models is therefore a change of the same stabilizer calculation, not a numerical analogy with angle defects. It also separates two archive notions that are easy to conflate: [switching-frame recovery uses a matrix kernel](./regular-tournament-switching-unique-and-paley-lex-defect.md), and [tournament clock automorphisms use a subgroup that preserves a selected orientation](./first-25-cyclic-class-clocks-exact-tournament-frame-cost.md). Here the admissible amplitudes are instead the representations with no stabilizer-fixed vectors anywhere in the pole orbit. No implication for the Fermat prime count, Moore existence, or Pollock sums is used.
