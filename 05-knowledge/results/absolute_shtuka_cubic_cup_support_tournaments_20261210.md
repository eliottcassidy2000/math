# Prescribe the directional support of cubic cups over the rationals

December 10, 2026. Generalizes the [73/307 split-at-three pair](absolute_shtuka_artin_all_cyclic_two_joint_three_20261210.md). Finite cubic cup supports need not satisfy an undirected reciprocity constraint. They form arbitrary directed graphs, including tournaments, over actual rational Galois characters.

For every finite directed graph without loops (both directions are allowed) there exist distinct primes \(p_1,\ldots,p_n\equiv1\bmod9\), with \(3\) a cube at each \(p_i\), such that
\[
  i\longrightarrow j \quad\Longleftrightarrow\quad
  p_i\text{ is not a cube modulo }p_j .
\]
Let \(\chi_j\) be a nonzero character of the cyclic cubic cyclotomic subfield at \(p_j\). Every linear combination of these characters lifts to a cyclic-nine character and vanishes locally at \(3\). For \(i\ne j\), the pair cup \(\chi_i\smile\chi_j\) is nonzero at \(p_i\) iff \(i\to j\), and at \(p_j\) iff \(j\to i\); it vanishes at all other rational places. Globally it vanishes exactly when both arrows are missing.

One literal directed triangle is \((73,271,523)\) in that order: \(3\) cubes at all three, and the matrix of \(p_i^{(p_j-1)/3}\bmod p_j\), off diagonal, is
\[
 \begin{pmatrix}
 -&28&1\\
 1&-&462\\
 8&1&-
 \end{pmatrix}.
\]
For this triangle the three pair cups are linearly independent: each has its unique nonzero restriction at a different conductor. More generally the same independence holds for the adjacent-edge cups in an oriented cycle of length at least three realized with no opposing arrows along those edges.

## Two eigenspaces let us prescribe the directions independently

Assume \(m\) primes already chosen, and put \(K=\mathbf Q(\zeta_3)\). Over \(K\), use the abelian cubic fields consisting of \(K(\zeta_9)\) and the \(m\) cyclic cyclotomic cubic subfields at the existing conductors, adjoined to \(K\). They give an elementary abelian group of rank \(m+1\): at each conductor \(p_i\) only its own field ramifies, and the final factor \(K(\zeta_9)\) ramifies at \(3\). The action of rational complex conjugation on this group is trivial.

Use separately the Kummer fields \(K(\sqrt[3]{3})\) and \(K(\sqrt[3]{p_i})\) for all existing primes. These have elementary abelian rank \(m+1\): at a prime above \(p_i\) its own radicand has valuation one and all the other radicands valuation zero, and \(3\) has valuation two at the prime above three in \(K\). Thus the radicands are independent modulo cubes. Complex conjugation acts by inversion on this group, by choosing real cube roots. The two composita intersect only in \(K\), since on the Galois group of any common intermediate quotient conjugation would act both trivially and by inversion, impossible nontrivially in an exponent-three group. All \(2m+2\) coordinates over \(K\) are therefore independent.

For a new rational prime \(q\), require \(q\) to split in \(K\), to have zero coordinate on \(K(\zeta_9)\) and on \(K(\sqrt[3]{3})\), and to have specified zero/nonzero status on all the other coordinates. The two fixed zero coordinates give \(q\equiv1\bmod9\) and \(3\) a cube mod \(q\). In a cyclotomic cubic coordinate the status tests whether \(q\) is a cube mod \(p_i\); in the Kummer coordinate at \(p_i\) it tests whether \(p_i\) is a cube mod \(q\). The statuses are invariant under conjugation in the full Galois group (inversion preserves zero/nonzero), so Chebotarev applies. If \(d\) of the \(2m\) directional conditions ask for nonzero, the density of these rational \(q\) is exactly
\[
                     \frac{2^d}{2\cdot3^{2m+2}}.
\]
Finitely many ramified primes are irrelevant. Iterating constructs the desired graph; even the initial pool has density \(1/18\).

## Interpreting the local and global cups

At \(p_i\) the character \(\chi_i\) is ramified, while \(\chi_j\) is unramified and nonzero precisely when \(p_i\) is not a cube modulo \(p_j\). Since the local field contains \(\mu_3\), these two nonzero characters are independent in a two-dimensional local Kummer space. The perfect alternating local cup pairing gives the claimed nonzero restriction. Away from the two conductors both characters are unramified and their cup is zero because that quotient has cohomological dimension one at three; at \(3\) they split, and at infinity odd coefficients give no cup. If neither arrow is present, restrict to \(K\) (index two, so restriction is injective) and identify the coefficients with \(\mu_3\). The Brauer–Hasse–Noether local-global injection makes the everywhere-local-zero class zero. Conversely a nonzero local restriction already detects the rational class.

Every cyclotomic character lifts through its degree-nine subfield, and so do their linear combinations. For two vertices with at least one arrow this yields exactly the earlier cyclic-exponent-two, joint-exponent-three phenomenon, including cases with a nonzero rational restriction at **only one** conductor. The construction does not assert anything about survival under Habiro pullback.
