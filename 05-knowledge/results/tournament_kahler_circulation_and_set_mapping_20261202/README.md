# Tournament geometry: the metric, the circulation form, and what they remember

This note extends the [adjacency-entropy and returning-probe construction](../tournament_holography_exact_reentry_20261202/README.md). It also draws a distinction from [Howe, Huffman, Kohlmeyer and Kruer's set-mapping construction](https://conjectures.io/v1/results/6f349986-c876-4902-8b27-52f19652d5cb/pdfs/6b24cf28-37a5-4f46-8157-60955b159e54): the latter gets uniform coverage by branching on a least site, using two levels of finite-field ratios, and repairing failures through sparse lists on the opposite parity of suffixes. One global additive readout cannot play that role (Section 4).

## 1. Intransitivity gives an integral alternating form

For a labelled tournament on \(n\) sites let \(S=A-A^\top\), with \(S_{ij}=+1\) for \(i\to j\). On the sum-zero Euclidean space \(V=\mathbf1^\perp\), use
\[
 K=P S P|_V,\qquad P=I-\mathbf1\mathbf1^\top/n,\qquad
 \omega(u,v)=u^\top K v .
\]
For the natural lattice \(\Lambda=V\cap\mathbb Z^n\), use basis \(b_i=e_i-e_n\), \(i<n\). The matrix entries of \(\omega\) in this basis are
\[
 S_{ij}+S_{jn}+S_{ni}.
\]
They are \(\pm1\) on transitive triples and \(\pm3\) on cyclic triples, with the sign remembering the direction of the circulation. In particular all off-diagonal entries are odd. A skew matrix of even order with odd off-diagonal entries has odd Pfaffian: each matching term is odd, and the number of matchings is odd. Thus for every odd \(n\), \(\omega\) is nondegenerate. For every even \(n\ge2\) its rank is exactly \(n-2\): skew symmetry gives the upper bound on \(V\), and the same Pfaffian test gives a nonsingular principal minor of order \(n-2\). The single null direction is rational, and may be quotiented out before applying the following construction.

For odd \(n\) put \(L=(-K^2)^{1/2}\), \(J_K=-K L^{-1}\), and \(g(u,v)=u^\top L v\). This is genuine flat Kähler geometry on \(V/\Lambda\): \(J_K^2=-I\), \(g\) is positive, \(g(J_Ku,v)=\omega(u,v)\), and all three tensors are constant. The complex structure is integrable (choose linear complex coordinates upstairs), and the differential form is closed. The form has integral periods because its lattice matrix is integral. The original Euclidean metric on \(V\) gives the reference Hilbert geometry; \(g\) changes its axes and scales according to the circulation spectrum. Tournament automorphisms preserve the lattice and all three structures; taking converse keeps the metric but changes the signs of \(J_K,\omega\). This is not a claim that arbitrary curved Riemannian or Kähler manifolds arise this way.

## 2. The full form remembers Hamiltonian counts, even when the volume does not

If two tournaments on the same labelled site set have equal centered forms, their difference \(D=S-S'\) has \(D_{ij}=D_{in}-D_{jn}\) by the lattice coordinates. Put \(a_i=D_{in}\), so all differences \(a_i-a_j\) lie in \(\{0,\pm2\}\). Therefore either they coincide, or \(a\) takes two values separated by 2. In the latter case every cross arc of those two parts was uniform and is reversed in the other tournament, and every internal arc is unchanged. Conversely such an exchange is invisible to the centered form. Thus this form distinguishes all **labelled strong tournaments**. Across the only possible ambiguity, \(T_1\to T_2\) versus \(T_2\to T_1\), the Hamiltonian count is unchanged by multiplication. In particular the full form, with its site coordinates, always determines that count. This does not claim uniqueness up to arbitrary isomorphisms of unmarked lattices or tori. It contrasts with the earlier 27/33 cut-entropy collision.

For \(n=2m+1\ge3\), the symplectic volume of the lattice torus is the absolute Pfaffian of the lattice matrix. The Euclidean covolume of \(\Lambda\) in \(V\) is \(\sqrt n\) since its Gram matrix is \(I+J\) of order \(n-1\). If \(\lambda_1,\ldots,\lambda_m>0\) are the paired singular values of \(K\), the volume is \(\sqrt n\prod_j\lambda_j\), and
\[
 2\sum_j\lambda_j^2=\|K\|_F^2=n(n-1)-2\|S\mathbf1\|^2/n .
\]
To see the norm identity, split the normalized constant direction off orthogonally. The two off-diagonal blocks of the skew matrix each have norm squared \(\|S\mathbf1\|^2/n\); all \(n(n-1)\) off-diagonal entries of \(S\) have unit absolute value. AM–GM yields a sharp extremal comparison
\[
                  \mathrm{Vol}_\omega \le n^{(n+1)/4}.
\]
Equality forces \(S\mathbf1=0\) and equal singular values, hence \(SS^\top=nI-\mathbf1\mathbf1^\top\). For regular tournaments the off-diagonal entry is \(4c-(n-2)\), where \(c\) is the number of common outneighbors of the pair (the common inneighbor count also equals \(c\)). Thus equality is exactly double regularity, with \(c=(n-3)/4\). This meets the established [doubly regular tournament/skew-Hadamard correspondence of Reid and Brown](https://www.sciencedirect.com/science/article/pii/0097316572900982), but starts from flat torus volume. Paley on seven sites attains 49; at \(n=57\) the bound is strict because \(c\) would not be an integer. That is **not** a statement about a Moore graph of degree 57. Already at order five, masks \((22,16,2,7,12)\) and \((24,17,3,6,12)\) have the same volume 5, but their respective path counts are 9 and 15.

## 3. A different topology from the same adjacency

Let \(\mathcal T(T)\) have as simplices all transitive subtournaments. Its minimal excluded faces are precisely the cyclic triangles: a shortest directed cycle in a tournament must be a triangle by considering its chords. Its full one-skeleton is complete, so topology is genuinely decided above the pair level. The complex of \(T_1\to T_2\) is the simplicial join \(\mathcal T(T_1)*\mathcal T(T_2)\). Thus \(k\) directed triangles in ordered join give a sphere \(S^{2k-1}\) and path count \(3^k\).

A contrasting family has circle homotopy type at every order \(a+b+1\), \(a,b\ge1\), but path count \(2+(2^a-1)(2^b-1)\). Reverse all incident arcs at an internal vertex of a transitive order, with \(a\) earlier and \(b\) later sites. Its transitive link is the disjoint union of the two simplices on those sides: a triangle using a vertex from each side is now cyclic. The whole complex consists of the simplex on the remaining sites with a cone on that link attached, and hence has the homotopy type of the suspension of the two-point space, \(S^1\). The count is the [one-apex weighted inversion formula](../chanpak_endpoint_product_tournament_switch_20261202/README.md) on the word \(1^a0^b\) (the inversion weights sum to \((2^a-1)(2^b-1)\), plus one adjacent descent). Thus preserving this topological observable does not preserve Hamiltonian growth. This topology and the flat Kähler torus are distinct objects.

## 4. Why the set-mapping construction needs more than canonical additive geometry

For \(N=2^d\) with \(d\ge2\), consider an unrestricted coloring of the form \(A\mapsto \Phi(\sum_{a\in A}u_a)\), with \(u_a\in\mathbb F_2^d\) fixed labels and \(\Phi\) a bijection onto the colors. This includes sign or orientation features only insofar as they are reduced to one fixed additive label per site. Coverage on a set \(Y\) is equivalent to its labels spanning the space. Averaged over all linear hyperplanes, at least \(N(2^{d-1}-1)/(2^d-1)>N/2-1\) labels lie in a hyperplane, since a nonzero label is in \(2^{d-1}-1\) of them and zero is in all. Hence some \(N/2\) sites fail to cover, and \(h\ge N/2+1\). Distinct labels attain this bound, so the barrier is sharp. It is a restriction on one additive architecture, not on all label systems. The linked paper's root-specific ratios and parity repairs are exactly the kind of nonlinearity that this test leaves open.

There is also a symmetry obstruction. For a set mapping equivariant under a group \(G\), the stabilizer of each input subset must fix some site outside it. This condition is sufficient orbit by orbit. In a Paley tournament on a field of size \(q\ge7,\ q\equiv3\bmod4\), take the subset consisting of zero and all nonzero squares. Multiplication by nonzero squares stabilizes it and is a tournament automorphism, but fixes no common outside point. Thus even on nonempty proper inputs, a fully symmetry-preserving tournament selector need not exist. The paper's auxiliary ordering and labels avoid such a restriction; they are not determined by adjacency alone. The constructive question for Chan–Pak is likewise which small choice of tags breaks a genuine obstruction without discarding the exact path information we want to reach.
