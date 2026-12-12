# Odd-triple probes under substitution and the binary quadratic form behind their silent pairs

[Hadamard's Paley(7) blowup](https://github.com/eliottcassidy2000/math/commit/278e1603f97cfc77f51cad5827c432c3a671cd3e) makes the random-three-slot quadratic detection rate sharp. The mechanism extends to an exact product law. The mixed term vanishes precisely when the inner adjacency is a binary idempotent; this condition imposes a genuine mod-8 restriction and has a geometric classification.

For a regular tournament \(H\) on \(s=2m+1\) vertices define \(B(H)\) as the number of triples with odd predecessor-minus-successor imbalance. Let \(P(H)\) count pairs for which their common-predecessor count differs from \(m\) modulo 2. Common predecessor and successor counts of a pair are equal by regularity. Let \(T\) be any regular outer tournament of order \(a\), and substitute equal-sized regular children \(H_i\) of order \(s\) (not necessarily isomorphic). Then
\[
 B(T[H_1,\ldots,H_a])=s^3 B(T)+\sum_i B(H_i)+(a-1)s\sum_i P(H_i).
\]
For a triple wholly in one child the contributions of external blocks cancel by outer regularity. For two marks in child \(i\) and one in \(j\), all other blocks cancel by equality of pair common counts in the outer tournament. The two marked blocks give with opposite signs the common-pair predecessor or successor count of the two marks and the singleton degree \(m\). A triple in three blocks inherits \(s\) times their outer imbalance; the marked blocks' internal contribution cancels, since a transitive outer triple has one source and one sink (each giving \(m\)) and a cyclic triple has neither. Since \(s\) is odd, this proves the parity census. If all inner children are Paley(7), then \(P=0,\ B=14\); taking a carousel outside recovers \(B=2n\) and the sharp bound.

## Silent pairs and complementary singular spaces

Work over \(\mathbb F_2\), let \(A\) be the adjacency and \(J\) the all-ones matrix. Regularity gives \(A^\top A=(J+I+A)A=mJ+A+A^2\), so \(P(H)=0\) iff \(A^2=A\) over \(\mathbb F_2\), as the diagonals already agree. More generally any odd-order tournament adjacency which is idempotent has constant degree **parity**: \(A+A^\top=I+J\), whose square is itself. Squaring the sum and using both idempotences gives \(AA^\top=A^\top A\), hence \(AJ=JA\). All parity row and column sums are therefore \(m\bmod2\), since their total is \(\binom{s}2\bmod2\).

Set \(W=\{x:\sum_i x_i=0\}\) with dot product and quadratic form \(q(x)=\operatorname{wt}(x)/2\bmod2\). Its polar form is the dot product on \(W\), which is nondegenerate alternating. On \(W\), \(A^\top=I+A\); if \(A\) is idempotent, its image and kernel are complementary isotropic subspaces, necessarily of dimension \(m\). In fact both are totally singular for \(q\): because \(A\) is a tournament adjacency with zero diagonal, \(x^\top A x=\binom{\operatorname{wt}(x)}2=q(x)\) on \(W\). On the kernel this is zero, and on the image it is \(x^\top x=0\).

Conversely, from an ordered pair of complementary totally singular subspaces \(U,V\) of \(W\), take the projection onto \(U\) along \(V\). Its adjoint is the complementary projection, and \(x^\top A x=\langle u,v\rangle=q(u+v)\). On the orthogonal complementary constant line extend \(A\) by multiplication by \(m\bmod2\). Then \(A+A^\top=I+J\) on the entire space. The quadratic form \(x^\top A x\) agrees with \(\sum_{i<j}x_i x_j\) on \(W\) and on the constant line, and their polars agree globally, so it agrees everywhere. In particular the diagonal entries vanish. This is exactly a tournament adjacency, idempotent, with the required parity (real degree regularity is an additional requirement).

The quadratic-space sign is
\[
 \sum_{x\in W}(-1)^{q(x)}=\Re(1+i)^s
 =2^{s/2}\cos(s\pi/4).
\]
Complementary totally singular subspaces make the sum \(2^m>0\), by summing \((-1)^{\langle u,v\rangle}\) over \(U,V\). Conversely a positive sign allows hyperbolic-plane splitting: find a nonzero singular \(u\), choose \(\langle u,v\rangle=1\) and add \(u\) to \(v\) if needed to make it singular, and split off their plane. The Gauss sum divides by \(2\) and stays positive, so iterate. Thus odd tournament adjacencies that are idempotent over \(\mathbb F_2\) exist exactly for \(s\equiv1,7\bmod8\), and correspond to the ordered decompositions above. For regular silent-pair tournaments this residue condition is necessary (the converse for all such orders is not asserted). Equal lexicographic products preserve idempotence: the binary adjacency is \(A_{\rm out}\otimes J_s+I\otimes A_{\rm in}\), and the two cross terms cancel using \(A_{\rm in}J_s=J_sA_{\rm in}\), while \(J_s^2=J_s\) for odd \(s\). In particular the regular examples include all powers of the order-seven seed.
