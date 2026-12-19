# Four primitive phase marginals already have an unbounded positivity penalty

Put six pairwise coprime integers (p<q<r_3<\cdots<r_6) greater than one on the edges of (K_4), and use the product of the three incident labels at each vertex as its modulus. Require the four arity residue laws to reset as *separate marginals*. If

    r₃ > pq+p+q,
then the positivity penalty over the root-count span is **exactly (p+q-2)**, and the unique shortest profile up to translation is given by the polynomial (Q[p][q]). The four moduli have overall gcd one, so the penalty can grow without bound without dilation. Since [three moduli never pay a positivity penalty](https://github.com/eliottcassidy2000/math/blob/3da4665ae0027e0e75fef511534f48fa68885429/research/weil-marked-tower-multiple-residue-reset-positive-window.md), four is the minimum number of marginals that can have this phenomenon.

This extends [Cauchy's exact four-modulus example](https://github.com/eliottcassidy2000/math/blob/a3dd4379782ecada56eabbcf7f56fc8906569b4d/research/cauchy-marked-tower-four-modulus-phase-reset-obstruction.md). The separation hypothesis simplifies the lower bound: before a third edge scale becomes visible, a whole periodic obstruction must already have been observed.

## A nonnegative multiplier of degree p+q−2

Let (M_v) be the vertex moduli. Distinct vertex moduli have gcd equal to their common edge label, and triple gcd one. Hence their least root polynomial is (Q=\prod_v[M_v]/\prod_e[r_e]), using ([d]=(1-z^d)/(1-z)). Remove the edges labelled (p,q); the remaining graph is connected and unicyclic. Assign its cycle edges to successive heads around the cycle and its tree edges to the vertices away from the cycle. Each vertex gets one distinct incident edge label (d_v). Thus (Q[p][q]=\prod_v[M_v]/[d_v]) is a product of geometric sums, giving the stated upper penalty.

## Any short multiplier must contain both geometric factors

Before degree (r_3) the coefficients of (Q) agree with those of

    (1−z)^2 / [(1−z^p)(1−z^q)] = 1/([p][q]).
Indeed the vertex moduli are all at least (r_3) (three labels meet at every vertex), as are the other four denominator powers. If (QH\) has nonnegative coefficients and (\deg H\le p+q-2), the initial coefficients through degree (r_3-1) therefore agree with those of (H/([p][q])).

Now (p,q) are coprime, so ([p][q]) has only simple roots, none equal to 1. Euclidean division writes (H/([p][q])) as at most a constant plus a proper fraction whose coefficients are periodic of period (pq) and have sum zero over one full period. This follows from partial fractions at the nontrivial roots of orders dividing (p) or (q). The separation assumption makes a full period beyond the constant polynomial part visible among the nonnegative coefficients of (QH). The proper fraction must therefore vanish, forcing ([p][q]\mid H). This proves both the lower degree and uniqueness at equality. The one-unit conversion between degree and support span is the fractional-fiber argument of the [three-modulus theorem](https://github.com/eliottcassidy2000/math/blob/3da4665ae0027e0e75fef511534f48fa68885429/research/weil-marked-tower-multiple-residue-reset-positive-window.md).

The argument identifies a positive-realization constraint, not a new congruence requirement or anything about arbitrary group towers.
