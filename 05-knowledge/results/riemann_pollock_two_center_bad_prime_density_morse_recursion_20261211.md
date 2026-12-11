# A quadratic recursion gives the missing bad-prime Pollock densities

The [independent-center local gate](https://github.com/eliottcassidy2000/math/blob/c0c9b577894146991201c1d88a0722f4c4b3d20f/05-knowledge/results/pollock_independent_adjacent_centers_exact_local_gate_20261211.md) characterizes solubility and gives the smooth good-prime density by an Artin trace. At every p≥5 the **whole bad-prime density** is also computable, including when a center is divisible by p or the singleton cubic has a repeated root. The correction comes from one local ternary quadratic form, with unequal coefficient valuations retained.

Work with nonzero centers C,D in Z_p (allowing half-integers), shifted target M=N−2T(C)−2T(D), and the equation

    T(w)+C x²+D y²=M,      T(w)=(w³−w)/6.

Define density as lim_{k→∞} p^(−2k) times the number of solutions modulo p^k. Denote the mod-p count by S_p. Let d be the number of unit centers among C,D.

## Separate the singular disk, then complete a square in it

The singular mod-p residues require 3w²=1 and zero radius in every unit-center direction; the other radii are free. The two critical values, if present, are distinct modulo p: at a critical point w₀ one has T(w₀)=−w₀/9. Thus for each M there is at most one critical residue. With no matching critical residue the density is exactly S_p/p².

If there is a match, lift that critical point uniquely to w₀∈Z_p. The smooth part contributes S_p/p²−p^(−d), since exactly p^(2−d) mod-p solutions were singular. On the singular disk use z=w−w₀∈p Z_p. Then

    T(w₀+z)−T(w₀)=(w₀/2) z² [1+z/(3w₀)].

Replacing z by z times the square root congruent to 1 gives a measure-preserving bijection of p Z_p (the derivative is a unit congruent to 1). The coefficient of the new square is w₀/2. Write the new z and every radius in a unit-center direction as p times a free coordinate; leave nonunit-center coordinates free. The resulting ternary form has diagonal entries

    p² w₀/2,    C·p^(2·1_(C is a unit)),    D·p^(2·1_(D is a unit)).

Let e be the minimum of their valuations (so e=1 or 2), and divide the form by p^e to obtain Q with a unit coefficient. Write b=M−T(w₀). There is no singular contribution unless p^e divides b. If it does, the exact contribution is

    p^(e−d−1) · α_Q(b/p^e),

where α_Q is the normalized quadratic density. The factor is the volume p^(−d−1) of the restricted coordinates times p^e for the output scaling. In particular, when both centers are units, the singular branch contributes p^(−1) times a unimodular ternary density at depth two, or zero at depth one.

## The diagonal quadratic recursion

For a ternary diagonal form Q with r unit coefficients, let N_r(c) be the number of solutions to its unit subform representing c over F_p. The smooth density is

    p^(1−r) [N_r(c)−1_(c=0 mod p)].

The only remaining residues have all r unit coordinates zero. Multiply those r input coordinates by p, and divide the resulting form by p^f, where f is the new minimum coefficient valuation. Call the resulting unit-normalized form Q'. If p^f does not divide c, stop; otherwise add

    p^(f−r) · α_Q'(c/p^f).

This is an exact recurrence by the same volume calculation. It terminates for c≠0, lowering valuation at every singular step. At c=0 it sums a rational periodic tail: the normalized valuation pattern is finite (its spread never exceeds the initial spread or 2), and the unit parts of the coefficients stay fixed. If E is the sum of the three normalized valuations, each step changes it by 2r−3f, so the accumulated multiplier is p^(−(Σ f + E_final−E_initial)/2). It decays geometrically even if an individual step can increase it. This also proves existence of the density in the zero-target case.

For two unit centers this specializes to the familiar unimodular ternary recursion: a unit target has density 1+χ(−det(Q)c)/p, a valuation-one target has density 1−p^(−2), and higher valuation adds p^(−1) times the density two digits down. Thus the singular factor depends on more than the number of cubic roots modulo p, even if both centers remain units.

## Exact controls

At p=11 take w₀≡251 mod 11³, so T(w₀)≡120 mod 11³. With C=D=1, the targets T(w₀)+11, T(w₀)+121 and T(w₀)+242 have densities respectively 109/121, 1, and 119/121. The last two have the same valuation of the critical displacement but different remaining units. Direct mod-11³ counts (convolving the two radius-square histograms and the singleton histogram) verified these and 25 other cases with zero, one, or two nonunit centers, including coefficient valuation two. This is a local density completion at p≥5; no circle-method conclusion or integral point in the physical Pollock box is asserted.
