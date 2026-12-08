# A unit-pentagon gate, planar mixed shears, and two exact uses of 27

Builds on [the tournament 3→5 classifier and finite-field trace](../three_to_five_trace_tower_20261208/README.md), [the mod-19 six-seven gate](../collatz_19_tournament_six_seven_gate_20261208/README.md), [the mod-247 mixed carry](../factorization_9_4_hexagon_19_20261208/README.md), and [Berggren's square and the Fermat ray](../fermat_berggren_fibres_moore_20261208/README.md). All hypotheses below distinguish actual plane edges, affine parity words, and integer record statistics.

## A genuine unit-distance five-state gate

Use the Euclidean regular pentagon of side one, whose diagonals have length phi and hence are not edges. Fix an edge's endpoints to colors 0 and 1. Let v be the vertex at distance two in the graph from both pinned endpoints. Its color is the three-state readout. The two connecting length-two paths from v to the endpoints choose their intermediate colors independently. In three colors there are exactly two extensions if v has color 0, two if it has color 1, and one if it has the third color. This is exactly the marked diagram {*} ⊔ ({0,1} × {0,1})→{*}⊔{0,1}, now on an actual Euclidean board. The axis swapping the pinned edge's two endpoints, combined with swapping their color names, fixes the singleton and interchanges the two rails. The extra choice is which intermediate color is used on the side that sees equal endpoint colors.

With q colors, a length-two path has q−1 middle choices if its endpoint colors agree and q−2 otherwise. Thus the pinned pentagon has fibers (q−1)(q−2) at each of the two pinned colors and (q−2)² at each of the other q−2 colors (the two-step adjacency matrix is (J−I)²=(q−2)J+I). In particular the small singleton is a specifically three-color phenomenon. This gadget is not an obstruction to six colors of the plane; the global problem also requires compatibility among translated and rotated overlapping copies. See the [primary five-color obstruction](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026).

## Exactly what a planar Jacobian needs to remember

Over a characteristic-zero field, the two shears (x+a f(y),y) and (x,y+b g(x)) each have determinant one. Combining their displayed changes in parallel gives (x+a f(y),y+b g(x)), whose Jacobian determinant is 1−ab f'(y)g'(x). Each one-switch axis passes; the mixed corner generally fails. The sequential edit (x+a f(y), y+b g(x+a f(y))) restores determinant one and is a polynomial automorphism. The reverse order is also an automorphism but generally gives a different map; for f(y)=y, g(x)=x their linear parts already differ at ab≠0.

This is also a recognition theorem within the fixed first-coordinate chart. If a polynomial map has X=x+a f(y) and constant nonzero Jacobian c with respect to (x,y), change coordinates from (x,y) to (X,y); its second component has derivative c with respect to y at fixed X. Thus it is cy+h(X), and the map is polynomially invertible. In particular, if f(0)=0, c=1, and the second component on y=0 is b g(x), the displayed sequential edit is forced. This is the exact correction that the separate axis tests cannot see. It does not provide a triangular coordinate of this form for a general planar Keller map.

## Three odd steps, sharp modulo-27 placement, and a literal two-coordinate lift

For a word of m shortcut Collatz steps, with exactly h odd steps at zero-based positions i_1<…<i_h, the affine formula is
    x ↦ (3^h x + Σ_(j=1)^h 3^(h−j) 2^i_j)/2^m.
The numerator's last term is a unit mod 3, so the landing sheet modulo 3^h is always a unit. Every specified word has its own legal source cylinder modulo 2^m: at each stage the current parity cuts exactly one half of the preceding cylinder because the odd numerator multiplier is invertible mod 2. On that cylinder the outputs form a progression of step 3^h, exactly, not just approximately.

For h=3, exact enumeration of the binomially many positions gives 1,4,7,11,15,17,18 distinct landing residues mod 27 for m=3,…,9. Thus **nine is the first common length** that hits all eighteen units. At length eight the only missed unit is 25. At length nine, odd positions (0,2,3) give (27x+29)/512 and the legal input 473 lands at 25. The other nine residues (multiples of three) cannot be hit by any three-odd word. These are statements over selectable sources, not alternative trajectories from the same starting integer.

Uniform construction: for arbitrary h≥1, m=4(h−1)+2 suffices to hit every unit mod 3^h. Work with the cleared target numerator. Among the last four available indices, two have the parity required by the target mod 3, and their powers of two are different mod 9. Choose one for which the residual after subtracting 2^i and dividing by 3 is still a unit. Discard the used and later positions; at most four are lost. Recur. At h=1 two positions suffice by parity. This is a target-dependent finite residue selector, not a global Collatz descent.

The earlier three-consecutive-odd map becomes multiplication by 27/8 in the centered coordinate X=x+1. **A literal two-dimensional realization** is the cotangent lift
    (X,Y) ↦ ((27/8)X,(8/27)Y).
Its determinant is one over Q_3, and it maps the integral sublattice Z_3 × 27 Z_3 bijectively to 27 Z_3 × Z_3. In the plane, the factor 27 is the index transferred from one axis to the other; on just the first coordinate it is three ternary digits of precision. More generally use 3^h/2^m for any marked word. A separate tangent: on F3² the two edits S:(x,y)↦(x+y,y), T:(x,y)↦(x,y+1) have all 27 joint transports (x+a y+c,y+b); the commutator contributes the central c-trit. This gives a genuine two-dimensional three-trit group, but it is not the Collatz map modulo 27, whose odd step is singular. In the Berggren tree 27 at depth three counts ordered words in three generators; the same integer comes from different operations on positions.

## Where 3³ first reverses a divisor-budget decision

Highly composite means a strict record of tau(n); superabundant means a strict record of sigma(n)/n. Both are multiplicative, but one counts divisors and the other weights them by reciprocal size ([Alaoglu–Erdős](https://www.ams.org/tran/1944-056-00/S0002-9947-1944-0011087-2/S0002-9947-1944-0011087-2.pdf)). Take n=2^a 3^b R with gcd(R,6)=1, a≥1. Moving one 2 to a 3 gives n'=3n/2. Then
    tau(n')/tau(n) = a(b+2)/((a+1)(b+1)),
    (sigma(n')/n')/(sigma(n)/n) =
      ((2^(a+1)−2)/(2^(a+1)−1)) ((3^(b+2)−1)/(3(3^(b+1)−1))).
The first increases iff a>b+1; the second increases iff 2^(a+2)>3^(b+2)+1. At the smallest divisor-improving a=b+2, these agree for b=0,1 and disagree for every b≥2. The first new 3-power on that boundary is precisely 3³. For 5040→7560, the divisor count rises 60→64 and the abundance ratio falls by the factor 400/403. Exact integer sieve finds this is the first separation of the two strict record lists: 7560 is highly composite but not superabundant. This is a genuine second role for 27 as a marginal exponent threshold, not an assertion that divisor abundance controls Collatz orbits.
