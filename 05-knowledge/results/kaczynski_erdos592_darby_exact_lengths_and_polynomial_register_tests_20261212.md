# Exact Darby counts can be kept together with polynomial tests on stored labels

The [joint six-length/mark-monoid result](./kaczynski_erdos592_darby_joint_six_lengths_and_exterior_monoids_20261212.md) and [Hadamard's joint construction](https://github.com/eliottcassidy2000/math/commit/ab3724c8eff1371ca5fdd0a9c2cd914acb94279e) permit ultimately periodic single-label transitions. The older [arbitrary bounded-register proof](https://github.com/eliottcassidy2000/math/commit/e97fa37f342d38ed7e1ab247b8c5876896cda830) did not include exact exterior lengths, because an exterior selector forced by an exact count need not lie in a separately thinned numerical set. There is an intermediate class where no such second thinning is needed: **fixed polynomial sign and congruence tests on a bounded number of stored numeric labels**.

## Statement

Allow an arbitrary finite-state reader of the ordinal-ordered pair word, with a fixed finite number of registers that can store the current raw numeric label, copy another register, or reset to one of finitely many fixed constants or a blank. Transitions and finite output can use any fixed finite collection of tests of the following kinds on current and stored labels:

* sign or equality of a fixed polynomial with rational coefficients;
* the residue of a fixed integer-coefficient polynomial modulo a fixed positive integer;
* ordinary order and equality, included as special cases.

Allow the palette the state outputs of any number of such readers **jointly** with all six exact exterior lengths and every exact numeric label and mark of the three interiors. Then it still has a monochromatic triangle on Darby's actual Γ₁. This covers comparisons like x+y vs z, xy vs z², or fixed divisibility and congruence tests, even when x,y,z were seen far apart. It does not allow registers to store arbitrary newly computed integers, a polynomial degree or modulus chosen dynamically from the data, or the final palette to access the raw exterior register labels beyond the stated finite tests.

## A cofinal numeric gap makes the tests finite-state

Take all physical labels to be positive multiples of the common D, incorporating all moduli and the stable monoid exponent of the construction. For the signs, clear denominators. There are finitely many polynomials even after substituting register constants and identifying slots representing the same physical label. Include their coefficient polynomials obtained by viewing each as a polynomial in any one remaining variable, and take a common degree bound d≥1 and coefficient-sum bound K≥1 for this finite family.

Insist that each new physical label x in the global clock satisfy

    x > 2K (1 + sum of all preceding labels)^d.

For any fixed test and any actual register equality and order pattern, arrange its distinct unfixed variables increasingly. If the resulting polynomial is zero identically, the sign is zero. Otherwise write it in powers of its largest argument x. Its leading coefficient is a nonzero integer polynomial in smaller arguments, and by induction is nonzero at their chosen values. Its magnitude is therefore at least one. If the highest power is x^m with m≥1, the combined lower powers have magnitude bounded by K(1+sum smaller labels)^d x^(m−1), so their sum cannot change the leading sign. The case m=0 simply reduces to the smaller arguments. Thus the outcome is the sign of the coefficient of the lexicographically leading monomial when variables are ordered by their actual label magnitudes, independent of the labels themselves. Congruence tests become constant because every physical label is 0 modulo the relevant modulus.

A finite controller can retain the weak order of the stored registers and which are fixed constants or blank. The arriving label is larger than all prior physical labels, and copying and resetting update that finite order record. Consequently on gap-separated schedules the entire decorated register machine is equivalent to a fixed finite-state machine on the marks. This still works if an interior label is copied and compared to later exterior labels. The palette may separately read the actual interior numeric labels; the machine's finite outputs factor through its per-run finite transition products (interior mark transitions are already known).

## Exact counts and the gap clock coexist

Use the [joint six-count and exterior mark-monoid construction](./kaczynski_erdos592_darby_joint_six_lengths_and_exterior_monoids_20261212.md) for those compiled transition monoids. It is unnecessary to require the emitted exterior labels to lie in any sparse Ramsey set. Before building the witness, take the one homogeneous set only for the six normalized count parameters and the exact interior labels.

Free physical labels can be chosen directly above the gap bound and in residue 0. A selector that adjusts an exact normalized count is determined by that count up to a fixed additive offset at the time of choice; choosing the count sufficiently far out in the very same homogeneous set makes its forced selector exceed the gap bound as well. Its residue was fixed by the normalization. Adjusting that selector does not change any earlier physical label or the length of a future observed interior. The right-side active selector lies *in* the interior read; it can itself be chosen from the common set arbitrarily large, in the already required residue. Later numeric labels inside a fixed countdown do not determine its number of steps. Thus all physical labels satisfy the gaps without sacrificing any of the exact counts or the ordered Ramsey slots. The shift-graph argument now gives the monochromatic triangle.

The gaps do not make an arbitrary finite numerical predicate canonical and do not carry a finite palette for unrestricted exterior data. This is a barrier for an enlarged joint reader, not a solution of [Erdős #592](https://www.erdosproblems.com/592).

Archive routes: [the earlier exact-register abstraction](https://github.com/eliottcassidy2000/math/commit/e97fa37f342d38ed7e1ab247b8c5876896cda830) contributes the finite order state; [the global signed-sum tape](./kaczynski_erdos592_global_clipped_signed_sum_tape_barrier_20261212.md) uses dominance at named sites to protect a different observation bank; [the two exact numeric schedules](./kaczynski_erdos592_darby_exact_exterior_one_endpoint_conflict_cliques_20261212.md) illustrate why a live countdown can wait while fresh labels are inserted without consuming its own steps.
