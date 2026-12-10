# The left prime-power energy band is driven by a Fermat quotient

December 10, 2026. Preserve the finite Collatz phase experiment of the [weighted energy recurrence](collatz_phase_weighted_energy_closed_reciprocal_binomial_20261210.md). The [right neighborhood](harmonic_collatz_phase_prime_power_neighbors_and_dyadic_dilogarithm_20261210.md) starts from a normalized pole that is always present. On the left, an alternating reciprocal sum can suppress that pole simultaneously across the entire band. The governing quantity begins with the base-two Fermat quotient, and has a stabilized higher-digit readout at every odd prime.

Let \(S_b=\sum_{r=0}^b\binom br^{-1}\), \(T_b=S_b-2\), \(A(b)=10(b-1)^2+16\). The established recurrence and energy are
\[
T_b=\frac1b+\frac{b+1}{2b}T_{b-1},\qquad E_b=A(b)T_b-14b+30-16/b .
\]
Fix an odd prime \(p\), let \(n=p^a\), \(a\ge2\), and take \(2\le k\le p-1\). Then
\[
p^{a-1}E_{n-k}\equiv A(-k)(k-1)2^{k-1}q_p(2)\pmod p,
\qquad q_p(2)=(2^{p-1}-1)/p.
\]
In contrast \(E_{n-1}\equiv4\pmod p\), a unit, independently of the Fermat quotient. If \(p\) is not Wieferich to base two and \(A(-k)\) is a unit, the left-band valuation is \(1-a\); the generic right-band valuation is \(-a\).

## A stable reciprocal sum, including deep cancellation

For \(a\ge d\ge1\),
\[
S_{p^a-1}\equiv S_{p^d-1}\pmod{p^{d+1}} .
\]
Indeed the reciprocal of the \(r\)-th binomial coefficient equals
\[
(-1)^r\prod_{i=1}^r(1-p^a/i)^{-1}.
\]
Only indices divisible by \(m=p^{a-d}\) matter modulo \(p^{d+1}\); their factors are the corresponding product for \(\lfloor r/m\rfloor\) at depth \(d\). Each block of \(m\) consecutive \(r\)'s is odd-length and its alternating signs sum to the sign of the block index. This proves the congruence. In particular the left boundary has a limit \(L_p=\lim_a S_{p^a-1}\) in \(\mathbb Z_p\).

Modulo \(p^2\), expand the depth-one product to \(1+pH_r\), with \(H_r=\sum_{i=1}^r1/i\). The sum of the signs from \(r=i\) through \(p-1\) is one for even \(i\) and zero otherwise. Thus \(L_p\equiv 1+\tfrac p2 H_{(p-1)/2}\equiv1-pq_p(2)\pmod{p^2}\). For the last step, expand \(\binom pi\equiv p(-1)^{i-1}/i\pmod{p^2}\) in \(2^p-2\) and use \(H_{p-1}\equiv0\pmod p\).

Depth two gives a short second-digit algorithm:
\[
L_p\equiv S_{p-1}(1-p^2q_p(2))\pmod{p^3}.
\]
Write \(r=jp+s\). The indices divisible by \(p\) give the depth-one unsigned product at \(j\). The rest contribute \(1+p^2 H_s\) modulo \(p^3\), since completed blocks sum to zero modulo \(p\). Summing the signs \((-1)^{j+s}\) factors the two sums, and the second is \(1-p^2q_p(2)\). At \(p=1093,3511\) the residues \((L_p-1)/p^2\bmod p\) are respectively \(606,3460\). These can be reproduced by starting with \(u_0=1\), iterating \(u_r=u_{r-1}r/(p-r)\bmod p^3\) for \(1\le r<p\), and summing the \(u_r\). Both primes therefore have a two-digit delay rather than the usual one-digit delay.

## How the boundary digit propagates

Reverse the recurrence:
\[
T_{n-2}=\frac{2}{n}[(n-1)T_{n-1}-1],\qquad
(n-1)T_{n-1}-1=1-S_{n-1}+nT_{n-1}.
\]
The first digit gives \(p^{a-1}T_{n-2}\equiv2q_p(2)\pmod p\). Subsequent reverse multipliers from \(n-2\) to \(n-k\) multiply to \(2^{k-2}(n-k+1)/(n-1)\); all added terms are \(p\)-integral. Multiplying the first digit by this unit and \(A(-k)\) proves the claimed band formula. The immediate predecessor \(E_{n-1}\equiv4\pmod p\) follows by substituting \(S_{n-1}\equiv1\pmod p\) directly.

More generally, if \(D=v_p(L_p-1)<\infty\), then for all sufficiently large \(a\) and every fixed \(2\le k\le p-1\),
\[
v_p(E_{p^a-k})=D-a+v_p(A(-k)).
\]
The boundary congruence preserves the first nonzero digit once \(a>D\), after which \(nT_{n-1}\) and all integral forcing terms cannot obscure the pole. The independent offset correction is \(A(-k)\), which is eventually constant in valuation. The screening numerator \(3b-5\) (where the [exact cutoff](harmonic_collatz_phase_exact_pure_screening_budget_cutoff_20261210.md) applies) simply adds \(v_p(-3k-5)\) to the negative of this energy valuation for large \(a\).

The distinction is therefore between cancellation shared by all the offsets (the one boundary scalar \(L_p-1\)) and cancellation visible only at selected offsets (the same quadratic appearing on the right). It is a discrete two-perspective readout of the symbolic energy, not a bound on actual Collatz trajectories.
