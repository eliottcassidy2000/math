# One quaternion clock in three geometries, and a curvature-to-trace bridge

The [5–6–7 flag work](../geometry_567_flag_carriers_20261004.md) separated the graph from its rotation data. The [Collatz carrier audit](../geometry_collatz_drift_carriers_20261004.md) likewise distinguishes an affine word and its marked axis from an actual triangle group. The [Chan–Pak fork work](../chanpak_fork_curvature_20261123/README.md) distinguished Lorentz boosts of exact slot counts from modular returns. This note gives two concrete continuations, keeping those distinctions: actual Leech coordinate symmetries on the Pisano carrier, and a trace bridge from the (2,3,k) curvature transition to the Fibonacci cat map.

## A marked Pisano half-turn lifts to a quaternion group in the Leech coordinates

Use the same parity-extended cyclic Golay code as in the [Pisano sextet note](../pisano_figurate_golay_24_20261202/README.md), with generator \(x^{11}+x^9+x^7+x^6+x^5+x+1\) and parity at coordinate 23. In the code there are 4,096 words. Use octad \(O=\{0,1,5,6,7,9,11,23\}\). The 16 selected clock values are indexed by original Fibonacci times \(n=5j\bmod120\), where \(3\nmid j\). The placement is

| \(j\) (steps of 3) | Coordinates |
|---|---|
| 1, 4, 7, 10, 13, 16, 19, 22 | 22, 10, 14, 2, 20, 12, 16, 8 |
| 2, 5, 8, 11, 14, 17, 20, 23 | 13, 19, 18, 17, 3, 15, 21, 4 |

Define permutations on all 24 coordinates, fixing unlisted points:

- \(g=(1\ 6)(7\ 9\ 23\ 11)(2\ 20\ 12\ 16\ 8\ 22\ 10\ 14)(3\ 15\ 21\ 4\ 13\ 19\ 18\ 17)\).
- \(h=(1\ 6)(9\ 11)(2\ 3\ 8\ 13)(4\ 20\ 17\ 22)(10\ 21\ 12\ 18)(14\ 15\ 16\ 19)\).

The replay checks preservation of all Golay words and the six tetrads, and verifies \(g^8=1,\ h^2=g^4,\ hgh^{-1}=g^{-1}\) on all 24 coordinates. The 16 normal forms \(g^a\) and \(g^a h\) are distinct, and already act regularly on the 16 selected points. Hence this is the generalized quaternion group of order 16, not the dihedral group of order 16. By the [standard Golay coordinate model](https://www.iti.zcu.cz/wl2018/pdf/wl2018_curtis_notes.pdf), these coordinate permutations are Euclidean Leech-lattice isometries.

On the clock, \(g:j\mapsto j+3\bmod24\), so it adds 15 to the Fibonacci index. The other generator maps \(j\mapsto-j\) on the \(1\bmod3\) strand and \(j\mapsto-j+12\) on the \(2\bmod3\) strand. The one-direction half-turn correction makes its square \(g^4\), not the identity. This gives the same encoding issue as the previous [split/Hamilton quaternion comparison](../moore_split_quaternion_chanpak_packing_20261201/README.md) in a genuine finite group action. Here \(g^4\) is the Pisano half-period swapping residues 5 and 25 and preserving the residue-15 mark. The four slices \(j\bmod4\) are cosets \(g^a\langle h\rangle\) from base point \(j=4\). The neutral tetrad is the coset of the identity. This is a lift of the chosen labeled layout, not a canonical action independent of placement.

## Exact distance comparisons without changing the group

On the regular orbit label \(g^a\) by the quaternion \(\exp(ai\pi/4)\) and label \(g^ah\) by \(\exp(ai\pi/4)j_{\mathbb H}\), with \(j_{\mathbb H}^2=-1\) and \(j_{\mathbb H}i=-ij_{\mathbb H}\). The action is left multiplication; the real map sending each coordinate basis vector of the 16-point permutation representation to this quaternion is an equivariant surjection onto \(\mathbb R^4\). Thus the common action is exact at the representation level, though the unit quaternions need not themselves be lattice vectors. The orbit consists of two orthogonal regular octagons. Its 15 other directions from any one point have angles \(\pi/4,\pi/2,3\pi/4,\pi\) with counts \(2,10,2,1\).

Use the same orthogonal action fixing a pole in the simply connected four-dimensional models of sectional curvature \(K=1,0,-1\). For radius \(R\) and direction angle \(\theta\), the distance \(d\) satisfies one formula:
\[
s_K(d/2)=s_K(R)\sin(\theta/2),
\qquad s_1(t)=\sin t,\quad s_0(t)=t,\quad s_{-1}(t)=\sinh t.
\]
It follows from the spherical and hyperbolic cosine rules (and the Euclidean chord formula). For \(K=1\) use \(0<R<\pi\); at \(R=\pi/2\) the orbit sits in the equatorial unit \(S^3\) and \(d=\theta\). For \(K=-1\) the group fixes the hyperbolic center: this is a finite rotational orbit, not a hyperbolic tessellation. Conjugation of the quaternions on the imaginary unit sphere instead factors through \(Q_{16}/\{\pm1\}\), the square's dihedral rotation group, with spherical reflection triangle (2,2,4). Factoring through antipodes is not the same operation as moving the same orbit from one curvature to another.

## A different bridge: the (2,3,5/6/7) boundary in one trace

Let \(z=2\cos(\pi/k)\), \(w=(z^2-3)/4\), and consider
\[
S=\begin{pmatrix}i&0\\0&-i\end{pmatrix},\qquad
R=\begin{pmatrix}(1-iz)/2&1\\w&(1+iz)/2\end{pmatrix}.
\]
These determinant-one matrices have traces \(0,1,z\) on \(S,R,SR\); thus projectively the defining relations are \(S^2=R^3=(SR)^k=1\). For \(k=\infty\) put \(z=2\), with no finite-order relation on \(SR\). Both preserve the Hermitian matrix \(\mathrm{diag}(-w,1)\). Its signature changes from definite to degenerate to indefinite at \(k=5,6,7\).

More precisely the [Fricke trace identity](https://arxiv.org/abs/0901.1404) gives
\[
\operatorname{tr}[S,R]=z^2-1,\qquad
2-\operatorname{tr}[S,R]=4\det G ,
\]
where \(G\) is the (2,3,k) reflection Gram matrix, with diagonal entries 1 and off-diagonals \(0,-1/2,-\cos(\pi/k)\) (in any consistent order). Thus the Gram curvature threshold is *the same zero* as the commutator trace threshold. At 5 the trace is \(\varphi\), giving a projective order-five elliptic commutator; at 6 the trace is 2 but the upper triangular commutator has off-diagonal entry \(-2(1-iz)/2\ne0\), so it is parabolic; at 7 the trace exceeds 2, giving a hyperbolic commutator in the indefinite real form. At the cusp \(k=\infty\), its trace is 3 and its expanding eigenvalue is \(\varphi^2\), so it is conjugate to \(Q^2=\begin{pmatrix}2&1\\1&1\end{pmatrix}\). In the inherited [cat-map note](../signature_axis_cat_map_rr_mrb_20261022.md) that matrix is already the integral modular commutator. Its 30th power is the actual mod-30 clock half-shift \(Q^{60}\); this is an equality of index shifts, not an identification of its infinite real orbit with the finite quaternion group.

The [figurate diagonal truncation](../pisano_figurate_golay_24_20261202/README.md) provides another, more limited, comparison: a pole of order five at 1 is the recurrence signature of a size-five unipotent Jordan block, which gives quartic growth. The untruncated series has a pole strictly inside the unit circle and therefore an expanding eigenvalue. This is the same unipotent/expanding distinction at the linear-algebra level, not a claim that the counting array has geometric curvature or that these constructions solve Chan–Pak.
