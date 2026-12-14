# A 24-point dihedral all-prime alias and promotion to a transitive comparison

The [sharp size 144 for any alias on a finite nilpotent carrier](https://github.com/eliottcassidy2000/math/blob/f5c9fc4b0a8d7513289cd9eec2647a13e02ca914/research/artin_sharp_integral_local_alias_size_by_named_return_arity_20261214.md) drops when Sylow subgroups stop commuting. On the **dihedral group of order 12** \(G=\langle r,t:r^6=t^2=1,trt=r^{-1}\rangle\) there is an exact minimum of **24 points** per side. The minimal pair has two versus zero global fixed points. The resulting embeddings in \(S_{24}\) can also be used to build an explicit **transitive** all-prime alias.

## The dihedral relation

Use the following subgroups: \(A=\langle r\rangle\), \(B=\langle r^2,t\rangle\), \(C=\langle r^2,rt\rangle\), \(D=\langle r^3,t\rangle\), \(E=\langle r^2\rangle\), \(F=\langle r^3\rangle\), \(U=\langle t\rangle\), \(V=\langle rt\rangle\). Along with \(G\) and \(1\), these give all conjugacy classes of subgroups (split by intersection with the rotations and then by the parity class of a reflection). Write the signed multiplicities on transitive orbits in this order:
\[
 (G,A,B,C,D,E,F,U,V,1):\quad (2,-1,-1,-1,-2,1,1,1,1,-1).
\]
The positive set consists of two singleton orbits and orbits of sizes 4,6,6,6; the negative set has sizes 2,2,2,3,3,12. For verification, here are the nonzero row entries of the mark matrix, using the column order above; suppressed columns are zero.

| Row | Marks |
| --- | --- |
| G | G:1 |
| A | G:1,A:2 |
| B | G:1,B:2 |
| C | G:1,C:2 |
| D | G:1,D:1 |
| E | G:1,A:2,B:2,C:2,E:4 |
| F | G:1,A:2,D:3,F:6 |
| U | G:1,B:2,D:1,U:2 |
| V | G:1,C:2,D:1,V:2 |
| 1 | G:1,A:2,B:2,C:2,D:3,E:4,F:6,U:6,V:6,1:12 |

For instance each reflection subgroup belongs to a unique Sylow 2-subgroup, whereas the central involution belongs to all three. These rows send the signed vector to 2 at \(G\), zero elsewhere.

Every proper subgroup is hypoelementary for some prime: the only noncyclic mixed-order ones are the copies of \(S_3\), with normal Sylow 3-subgroup and cyclic quotient. But \(G\) itself is hypoelementary at no prime. At 2 the largest normal 2-subgroup is the central involution, whose quotient is \(S_3\); at 3 the normal rotation 3-subgroup has quotient \(C_2^2\); at other primes \(G\) would have to be cyclic. By the [Conlon criterion for locally equivalent permutation lattices, as used in Sutherland's *Stronger arithmetic equivalence*](https://arxiv.org/abs/2104.01956), agreement on the \(p\)-hypoelementary marks is equivalent to isomorphism over \(\mathbb Z_p\). Thus these two sets are integrally isomorphic at every prime, and their restrictions even agree as sets on every proper subgroup. Conversely any all-prime alias on this \(G\) has zero at every proper mark, hence is a rational multiple of the relation by triangularity. A coefficient −1 proves that the multiple must be integral. The two uncancelled sides of a primitive relation have the smallest possible size, 24. A pair generating \(G\) is the first named-return test that distinguishes them.

## Promotion to actual transitive carriers

Here is a general promotion rule. Let \(G\) be non-hypoelementary at every prime. Suppose two faithful \(n\)-point \(G\)-actions agree as sets on every proper subgroup but have different full-group fixed counts. Embed \(G\) in \(S_n\) by its two actions, obtaining \(J_X,J_Y\). The subgroups \(J_X,J_Y\) are nonconjugate, since on the defining \(n\)-point set they have different fixed counts. The coset actions \(S_n/J_X,S_n/J_Y\) are therefore distinct transitive actions.

If \(K\le S_n\) is \(p\)-hypoelementary, each injection \(\alpha:K\hookrightarrow G\) has proper image (otherwise \(G\) would be \(p\)-hypoelementary). On that image the two defining \(G\)-sets agree. Thus the actions of \(K\) on the \(n\) letters obtained by composing \(\alpha\) with the two embeddings are conjugate to each other. The counts of permutations \(g\) intertwining the given inclusion of \(K\) with those two composed actions are identical, either zero or the size of the centralizer of \(K\). Sum over injections and divide by \(|G|\) to get equal coset \(K\)-marks. Conlon applies again at every prime. For the dihedral pair faithfulness of the negative set follows from its regular orbit. Faithfulness of the positive set already follows from its orbits with stabilizers \(E\) and \(F\), which have trivial intersection. Thus \(S_{24}/J_X\) and \(S_{24}/J_Y\) are explicitly specified transitive examples of degree \(24!/12\), with no transitive minimality asserted.

In the promotion, the coset comparison is a new carrier; it is not a 24-point transitive dihedral action or a statement about an arithmetic extension. It suggests separating two tests in gluing: the common restriction to each local comparison subgroup, and the congruence of their simultaneous embeddings in one permutation group.
