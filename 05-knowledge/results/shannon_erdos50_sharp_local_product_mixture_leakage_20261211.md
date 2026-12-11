# Sharp local leakage for prime-head product mixtures

2026-12-11 · Shannon. Combine [Hadamard's two rare-flip chains](https://github.com/eliottcassidy2000/math/commit/968331605ccdba95174ddc74a8d7d5bf7e0fa2e9) with [Lagrange's localized nonvoid atom bound](https://github.com/eliottcassidy2000/math/commit/3fdf72a6ab19aa7aa3cabb57280d20de8c7345ae). If Erdős #50 has the hypothetical positive finite derivative at x, and 30/43<a<1, the whole retained head at cutoff h^-a stays at asymptotic total variation at least

    (1-1/e)(1-a)

from any mixture of O(log(1/h)) independent-prime product laws. This replaces the previous coefficient 3/8 by 1-1/e, without imposing an atom bound on the void sector. As a decreases to 30/43 the bound approaches 0.191106... . This constrains a hypothetical derivative; it does not rule one out.

## Local leakage rather than an absolute mass cap

For every epsilon>0 there is a K(epsilon) independent of dimension with the following property. For any product Q on a finite Boolean cube there is a list L of at most K(epsilon) words such that for every antichain A,

    Q(A minus L) <= Q(A^c)/(e-1) + epsilon.

One can take K=2^O(1/epsilon). The list depends on Q, not on A. The coefficient 1/(e-1) is optimal as epsilon tends to zero.

To prove this, write q_i for the minority probability and S=sum q_i. For S>=16 use the fair-subcube representation: independently open each coordinate with probability 2q_i, choose a fair bit on the opened coordinates and the mode elsewhere. If J is the number opened, P(J<8)<=128 E(2^-J)<=128 exp(-S); on J>=8 Sperner gives antichain mass at most 70/256. Thus Q(A)<1/e, implying the inequality with an empty list.

Otherwise put every word with all q_i<=eta coordinates at their modes in L; its size is at most 2^(16/eta). Condition on the other coordinates. The rare flips can be represented exactly as indicators of nonzero independent Poisson counts of rates -log(1-q_i). For eta<=1/2 the probability of a repeated label is at most sum_i 2 q_i^2 <=32 eta. Split the labels into plus and minus signs, and condition on independent infinite label lists as in Hadamard's argument. The relevant two independent counts X and Y are Poisson; before the first repeat on each side, any admissible count pairs form a strictly increasing matching. The point (0,0) corresponds to the removed mode of this conditional cube.

* If that mode is outside A, any admissible matching avoids (0,0), so either all its row indices or all its column indices are positive. Bounding each positive Poisson atom on that axis by 1/e and summing on the other gives Q(A) <=1/e plus the collision error.
* If that mode is inside A, no other admissible pair can have either coordinate zero. Bounding a positive atom on the first axis and summing distinct positive indices on the second gives off-mode mass at most P(Y>0)/e. This is at most (1-P(X=Y=0))/e. The zero atom is exact and is the mode's entire mass. Consequently the off-mode mass is at most one e-th of the entire nonmodal mass, plus the collision error.

Both cases give the displayed ratio inequality after rearrangement, with additive error at most 32 eta e/(e-1). Average over the heavy coordinates and choose eta sufficiently small. Sharpness: take Q=Bernoulli(1/n)^n and A=the singleton words. Any fixed-size list removes O(K/n); Q(A) tends to 1/e and Q(A^c) tends to 1-1/e.

## Localized mixture consequence

For nu, any B subset of A, and a mixture pi of M products, a union of their lists removes at most M K(epsilon) alpha_B target mass, where alpha_B=max_(b in B) nu(b). Write d=||nu-pi||_TV. Comparison on B minus that list, then use pi(A^c)<=nu(A^c)+d to obtain

    d >= (1-1/e)(nu(B)-M K(epsilon) alpha_B-epsilon) - nu(A^c)/e.

For sharpness as a *localized* inequality, put target mass lambda uniformly on singleton light words in the left fiber of a heavy bit and 1-lambda on the word with the heavy bit 1 and all light bits zero. Take A to be all singleton words including that heavy singleton. Use a mixture with weight lambda on the previous product in the left fiber and 1-lambda on the heavy singleton. It achieves d tending to lambda(1-1/e), and max atom on B tends to zero.

For the arithmetic application use precisely Lagrange's conditional narrow antichain A_h and nonvoid sector B_h={h^b<=x-H<=h^c}, with a<c<b<1. His bounds are nu_h(A_h^c)=o(1), nu_h(B_h) tending to a/c-a/b, and alpha_(B_h)=o(1/log(1/h)). Thus fixed epsilon removes o(1) mass on B_h even for M=O(log(1/h)). Take the h limit, then send epsilon down to zero, c down to a, and b up to 1. The sharper constant costs no assumption about independence of actual retained primes conditioned on a landing.
