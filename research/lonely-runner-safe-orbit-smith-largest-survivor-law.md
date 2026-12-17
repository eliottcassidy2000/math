# Safe orbit rows inflate only the largest surviving p-primary factor

For the [complementary orbit presentation](https://github.com/eliottcassidy2000/math/blob/7c51827e3b5cd1aae3a571d5c327bef60b5aff96/research/littlewood-lonely-runner-joined-orbit-complement-rank-one-smith.md), let S=diag(a_i)−1 b^T with gcd(a_i,b_i)=1, and assume D=det S is nonzero. The fixed free directions from the original orbit model are not included in S.

Fix an auxiliary prime p. Let e_1<=...<=e_r be the **positive** valuations of the a_i, and let E=v_p(D).
* If r=0, there is at most one nonunit factor, of exponent E (omitted if E=0).
* If r=1, there is no p-primary factor.
* If r>=2, the exact positive exponents of S are
      e_1,...,e_(r-2), E−sum_(j=1)^(r-2) e_j.
In particular, compared with the combined bank (which removes the largest raw exponent), the safe-only bank can inflate the largest surviving exponent but does not alter any smaller ones. If the largest raw exponent occurs only once, there is no inflation at that prime. New primes can occur in the r=0 case.

**Proof over Z_p.** Introduce J, with rows a_i t_i−J and J−sum b_i t_i. For each unit a_i eliminate t_i by substituting t_i=J/a_i. If no singular indices remain, the presentation is scalar. Otherwise the remaining last row is cJ−sum_{i=1}^r b_i t_i for c in Z_p. Use J=a_r t_r and then eliminate t_r; its coefficient c a_r−b_r is a unit. The remaining matrix has form diag(a_i)_(i<r) times I−u v^T, where up to a choice of sign convention u_i=(a_r/a_i)/(c a_r−b_r) and v_i=b_i. All u_i with e_i<e_r vanish mod p.

If the maximum occurs only once, I−u v^T is a unit matrix modulo p and the claim follows. Otherwise eliminate all rows with e_i<e_r first. Their leading block in I−u v^T is unimodular, so column operations first make those rows coordinate rows. Lower rows can then be cleared using integral row operations because each lower scaling a_i is divisible by all the earlier scalings. The remaining block has equal valuation e_r, and its normalized matrix is still identity minus rank one (take the Schur complement of the low block). It therefore has at most one nonunit invariant. Taking the determinant gives its exact last exponent. Elementary eliminations in the augmented presentation only remove unit factors.

Adding **any one raw bad row** to the safe bank imposes J=0 in this presentation, since all a_i t_i already agree with J. Thus the repaired quotient is always that of both banks, independent of the orbit read. For the physical 323-column example, this removes a cyclic subgroup of order 1932/6=322, leaving Z/6. Among the independent abstract orbit controls, a=(8,3,2,5,8), b=(15,19,15,9,25) has det −37696: the raw 2-exponents (1,3,3) become (1,5) under the safe bank and (1,3) under both banks.

Checked 3,840 prime-by-matrix cases: 480 coprime-coordinate rank-one presentations of orders two through five, using the gcd of all exact minors at each order rather than mod-p ranks alone. This is specific to the marked consecutive-window orbit presentation; it does not claim the same Smith shape for general joined speed masks.
