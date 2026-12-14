# Simultaneous signed affine rigidity on contracting primes and a finite CRT factor

The [shared-image translation criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/dd4d0c78b63e7281a56c2301aa364a40006dd462/cards/marked-ray-escape/pascal-seam-two-stage-transition-rigidity.md) works on one marked \(p\)-adic coset. The [slope-iteration refinement](https://github.com/eliottcassidy2000/math/commit/87464c73423ea9b7727ebb5d4e87d34809286440) removes the shallow-slope restriction at one prime. Here a single translation controls any finite family of contracting primes, and a separate projection classifies the finite CRT factor *without* asking for one exponent that makes that translation a unit modulo the finite factor.

Let \(A>1\) be odd and let \(\mathcal P\) be any nonempty subset of its prime divisors. Put \(X=\prod_{p\in\mathcal P}\mathbf Z_p\), take any odd \(b\ge1\) coprime to \(A\), and work on \(X\times\mathbf Z/b\). For a nonzero integer \(c\), define the two labeled affine maps
\[
 H(x)=x/2,\qquad F(x)=(A x+c)/2.
\]
Coordinates and maps are branch-labeled everywhere; this is not the parity-guarded Collatz map. For **all** continuous self-maps commuting with both labels, no bijectivity or modulus-preservation assumed, the following describes the complete centralizer:
\[
 C(x,t)=(x,t+\eta(t\bmod g)),\qquad g=\gcd(c,b),
\]
where \(\eta:\mathbf Z/g\to\mathbf Z/b\) satisfies
\[
 \eta(2^{-1}u)=2^{-1}\eta(u),\qquad
 \eta((A/2)u)=(A/2)\eta(u)
\]
on the indicated rings. In particular \(\eta(0)=0\), so the anchor need not be assumed. If \(c\) is a unit mod \(b\), \(g=1\) and the only centralizer is the identity; negation is the unique continuous labeled intertwiner changing \(c\) to \(-c\). The assertion permits \(c\) nonunit in any of the contracting \(p\)-adic factors.

## 1. Project off the contracting coordinates to read the finite factor

On \(X\), the affine branch tends uniformly under iteration to its fixed point \(\xi=c/(2-A)\), because \(A/2\) is strictly contracting at all its named primes. On \(\mathbf Z/b\), \(F\) is a permutation. Take successive powers of \(F\) that are multiples of its finite permutation order. They converge uniformly to the projection \((x,t)\mapsto(\xi,t)\), which therefore commutes with \(C\). The finite output of \(C\) depends only on \(t\), and commutes with the two finite maps. This projection is crucial; one cannot simply assume that an arbitrary continuous intertwiner respects CRT coordinates.

On the finite factor \(H^{-1} F H F^{-1}\) is translation by \(c/2\). Commutation with \(H\) and \(F\) is equivalent to commutation with translation by \(c/2\) and with the two dilations \(2^{-1}\) and \(A/2\). Translation generates precisely \(g(\mathbf Z/b)\), so the displacement of a commuting map is constant on cosets modulo \(g\). The two dilation equations are exactly the displayed conditions. At zero, \(2^{-1}-1\) is a unit modulo odd \(b\), so the displacement vanishes. No condition involving the order of 2 relative to the contracting primes has been used for this finite factor.

## 2. One shared coset across all contracting primes

Choose powers \(H^N\) and \(F^K\) acting identically on \(\mathbf Z/b\). Restrict the **\(X\)-component** of \(C\) to any fixed finite input \(t\). It commutes on \(X\) with the homothety given by multiplication by \(\lambda=2^{-N}\) and with the affine contraction \(L=F^K|_X\), whether or not the finite output equals \(t\). The restriction fixes zero: \(1-\lambda\ne0\) in each fraction field, so the homothety has no other fixed point in \(X\).

Write \(\alpha=A/2\), \(a_p=v_p(A)>0\), and \(\nu_p=v_p(c)\). An iterate \(L^j\) has slope \(\alpha^{Kj}\) and intercept \(b_j=\xi(1-\alpha^{Kj})\), hence \(v_p(b_j)=\nu_p\) since \(2-A\) is a unit at every named \(p\). Set
\[
 O=\operatorname{lcm}_{p\in\mathcal P}\operatorname{ord}_p(\lambda),
 \qquad w_p=v_p(\lambda^O-1).
\]
All \(w_p\) are finite and positive, as \(\lambda\) is a nontrivial rational power of 2. Choose \(j\) so large that \(a_pKj-\nu_p\ge w_p\) at every \(p\), and put
\[
 t_0=O\prod_{p\in\mathcal P}p^{a_pKj-\nu_p-w_p}.
\]
Odd-prime lifting the exponent gives \(v_p(\lambda^{-t_0}-1)=a_pKj-\nu_p\) simultaneously; factors belonging to the other primes are units at \(p\). Conjugating \(L^j\) by the \(t_0\)-th homothety power changes its translation by \(q_j=b_j(\lambda^{-t_0}-1)\). The two image cosets are **the same**:
\[
 Y=b_j+\prod_{p\in\mathcal P}p^{a_pKj}\mathbf Z_p .
\]
The vector \(q_j\) has the exact generating valuation at each named prime. Its integer multiples are dense in the product subgroup by CRT, because the primes are distinct. Comparing the two maps on the identical source, their commutation gives \(C_X(y+q_j)=C_X(y)+q_j\) on \(Y\) for the fixed finite input. The restriction fixes \(b_j=L^j(0)\); it therefore fixes \(Y\) by continuity along all these multiples. Injectivity of \(L^j\) fixes all of \(X\). This works separately for every finite input, completing the asserted classification. Conversely every displayed map visibly commutes with both labels.

For example \(A=15,c=1\) gives a unique signed intertwiner on \(\mathbf Z_3\times\mathbf Z_5\times\mathbf Z/7\), even if an exponent used to generate the contracting directions is a multiple of the order mod 7. There is no contradiction: the finite direction is recovered by the limiting projection and by its own affine group, not by pretending that the same coset calculation is a unit translation there. No result on integer parity-guarded descent follows.

Archive routes: the [golden Pisano gap horizon](../05-knowledge/results/prime_gap_horizon_golden_pisano_p2qr_20261209.md) keeps separate order and valuation records; the [hexagonal Collatz comparison replay](../05-knowledge/results/session140_collatz_hexagonal_geometry_20261102/VERIFICATION.md) distinguishes a finite modular certificate from a compatible tower; the [synchronized inert-prime marks](../05-knowledge/results/fermat_inert_prime_mark_density_quadratic_character_coupling_20261212.md) motivate solving the common-prime constraints simultaneously instead of inferring them from free local choices.
