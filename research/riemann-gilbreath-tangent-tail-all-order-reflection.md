# Tangent tails: midpoint reflection removes every odd relative order

The [finite skew calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) gets zero relative third order. In the analytic two-branch regime the same cancellation holds at every odd relative order, even with the switch displacement kept exactly.

Let s be the positive tangent contact, M its tangent slope, and R(z)=Ms(1+z)−Δ(s(1+z)). Assume Δ is analytic near s, R(0)=R'(0)=0 and R''(0)>0. In the cell [sk,s(k+1)] put n=k+1/2, t=1/n, and u=U/s−k. The left branch of H(U)=MU−G(U), divided by t, extends analytically through t=0 as

    A(t,u) = (1−t/2) R(tu/(1−t/2))/t².

The right branch, divided by t, is exactly A(−t,1−u). At t=0 their difference is R''(0)(u−1/2), with derivative R''(0)>0. For all sufficiently small signed t the derivative remains positive uniformly on [0,1], and the endpoints retain opposite signs. Thus the unique switch c(t) is analytic by the implicit function theorem, with c(−t)=1−c(t).

For any fixed real q define

    J_q(t) = ∫_0^1 (1+t(u−1/2))^(−q) min{A(t,u), A(−t,1−u)} du.

Splitting at c(t) proves real analyticity; reflection u↦1−u proves J_q(−t)=J_q(t). In particular a fixed-boundary expansion that loses the moving strip may give wrong even coefficients, but it should never produce odd coefficients. More generally an extra centered moment (u−1/2)^r changes this rule to parity (−1)^r.

For p>0, integration twice by parts on a tangent cell gives ∫ U^(−p)dG' = −p(p+1)∫ H(U)U^(−p−2)dU (H and H' vanish at the two endpoints). Its exact form is

    −p(p+1)s^(−p−1) n^(−p−3) J_(p+2)(1/n).

Now sum from n=k+1/2. Each monomial in the analytic even series contributes a midpoint power tail. Euler–Maclaurin on that tail has only even Bernoulli corrections, since B_(2j+1)(1/2)=0, including B_1. The summed remainder after truncating J at degree 2m is O(k^(−p−2−2m−2)). Consequently the only possible powers, to arbitrary finite order at exact tangent boundaries D=sk, are

    k^(−p−2), k^(−p−4), k^(−p−6), … .

In particular the fourth-order formula in the skew note can take remainder O(k^(−p−6)), with no new coefficient calculation. The symmetry is exact before expanding, not an approximation that replaces the true switch by 1/2.

Archive dictionary: the [centered ledger](https://github.com/eliottcassidy2000/math/blob/617eacf58c2b55b50696d423afa034a6d7cc74f7/research/euler-gilbreath-tangent-ledger-second-order.md) removes odd midpoint summation terms; the [gluing atlas, A06](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) says to retain cost under an exchange of charts; the [terminal parity quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/f5093182bf4860579eab2b208f5a9e225c63f40f/concepts/exact-vs-noisy-traces/endpoint-conditioned-terminal-parity-even-pool-law.md) has an analogous involution deleting odd characters, though not the same observable. Here the relevant involution exchanges both branch labels and the sign of inverse midpoint size. This is a result about the Gaussian model, not consecutive-prime asymptotics.
