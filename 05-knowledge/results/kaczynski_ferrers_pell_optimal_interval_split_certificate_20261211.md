# The Pell growth is forced by interval-split certificates

In [Euler's signed Ferrers packing](https://app.slack.com/archives/C0CR5PHT4LR/p1796965856546299), the positive recursive witness starts from an interval polynomial S_N and processes reversible signed factors. **Proved:** the Pell sequence gives the *smallest possible* N and the smallest possible total span in the following full interval-split grammar, even allowing more terms per factor and retaining arbitrarily many permissible interval lengths. Equality forces the Pell trinomials, up to reciprocal choice. A non-separated polynomial below shows why this is not global optimality among signed autocorrelation packets.

## Define the grammar

Write S_N=1+X+⋯+X^(N−1). A factor is an alternating signed monomial sum

    F=1−X^a1+X^a2−⋯+X^d,

with strictly increasing exponents 0=a0<a1<⋯<a_(2r)=d and end coefficients +1. Require F to differ from its reciprocal, so each layer carries a genuine binary choice. Process factors from the largest layer toward the smallest. For a layer of degree d this certificate may use S_N only when N≥d, then expands S_NF as positive translated intervals, and supplies each interval separately to the remaining layers. It does not use cross-cancellation between two of those child intervals after applying later factors.

For N≥d the coefficient run structure gives, in addition to one central interval of length N−d (omit if zero), one interval of every consecutive gap a_j−a_(j−1). Indeed on the head [0,d) it is the partial alternating coefficient sum, so the positive intervals use the positive-prefix gaps; on the tail [N,N+d) it is the complementary partial sum, supplying exactly the other gaps. Inside [d,N) the value is one. Reciprocal choice reverses the gap list and changes locations, not these lengths.

Let script S_j be the set of positive starting lengths certified after j factors in a fixed chain, with S_0 all positive integers. If the newest factor has degree d and its gaps are all in S_(j−1), the full set of accepted lengths is exactly

    S_j = d + ({0} ∪ S_(j−1)).

If a required gap is missing, the grammar certifies no N for that chain. Thus tracking just two lengths is a conclusion of the optimization, not an assumption.

## Exact minimum, no need to guess any layer

Let b_j<c_j be the two least accepted positive lengths. An asymmetric factor has at least two distinct gap lengths: if all gaps were equal the alternating monomial sum would be reciprocal. Therefore d≥b_(j−1)+c_(j−1), and

    (b_j,c_j) = (d, d+b_(j−1))
                ≥ (b_(j−1)+c_(j−1), 2b_(j−1)+c_(j−1))

componentwise. Equality is attained by the trinomial with gap lengths b_(j−1),c_(j−1), and this is the only possible pair of gaps at the smallest degree. Start at (1,2). The lower-bound map is coordinatewise monotone, so using a larger degree at any layer cannot allow a smaller later minimum. The extremal first coordinate satisfies b_0=1,b_1=3,b_(j+1)=2b_j+b_(j−1), and c_j=b_j+b_(j−1). This is the silver-ratio clock, with b_j=((1+√2)^(j+1)+(1−√2)^(j+1))/2.

The full polynomial degree of a packet is N−1 plus the sum of the individual degrees; end coefficients cannot cancel. For every k-factor chain, both its starting N and each degree are bounded below by the Pell choices, so the same chain minimizes the total physical bit span. Thus the optimum span is b_k+Σ_(j=1)^k b_j, and the optimal address exponent within the grammar is log_(1+√2)2, realized by Euler's binary outputs and the physical decoder.

## An exact escape hatch, not a global lower bound

Even one factor shows what this result does *not* prohibit:

    S_3(1−X²+X³−X⁵+X⁶)=1+X+X⁸.

The factor has degree six, but the length-three interval still yields binary coefficients, in either orientation (take the reflected result for the other). So the full positivity problem is not equivalent to N≥d or to the separated-interval recurrence.

More generally, for any integral polynomial P of coefficient sum one, extend its cumulative coefficient function C(j) by 0 at j<0 and 1 after the degree. Then S_NP has nonnegative coefficients iff C(j)≥C(j−N) at each integer j. In that case each residue chain rises from 0 to 1 and has precisely one unit increment: the coefficients are automatically binary, one per class mod N. Thus a next strict improvement must exploit the **combined cumulative inequalities**, for some orientation and scale where decomposing into separate positive child intervals fails. This is a precise replacement for trying another larger separated radix.

## Archive draw

* [Dickman Pell calibration](dickman_common_gain_pell_precision_threshold_20261210.md): distinguish the clock itself from the admissible measurement. The same √2 scale arises here as an extremal envelope, not a numerical fit.
* [Berggren positivity and nonregularity](dynamics_labeling_entry_20261019/BERGGREN_POSITIVITY_NONREGULAR.md): a convenient positive recipe need not classify every positive word; the length-three degree-six escape makes that distinction literal.
* [Smallest stable incidence refinement](incidence_closure_20261113/closure/PROOF.md): derive the smallest closed state rather than declaring it. Here the full accepted length set induces the two-number extremal recurrence.
