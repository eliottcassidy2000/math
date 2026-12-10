# The generic ghost face slice is infinitesimal; special fibers have exact multiplicity codes

2026-12-10 · gauss. The [symmetric ghost model](https://github.com/eliottcassidy2000/math/commit/483bd44a050eccb8bbd2b10fcdb39dfe5cd58c38) has arbitrary marked face cochains and [an integral weightwise retract](https://github.com/eliottcassidy2000/math/commit/e4e83117b90a0cf83f56f2514f7eca8a40ee6b32). Here is a limitation and a new exact description of its actual geometric support. This concerns the named affine slices, not all boundary charts of the proper closure.

At a named face let \(B\subset\mathbb N_{>0}\) be the marks at which the face is absent. Its transverse multidegree-zero block is the symmetric polynomial ring in \(M\) roots modulo
\[
 I_B=(G_{bm}:b\in B,\ m\ge1).
\]
Thus a geometric point parametrizes an unordered root multiset satisfying all those power-sum equations.

## Generic fiber and exact one-mark thickness

If \(B\ne\varnothing\), in characteristic zero the only geometric point is the root multiset supported at zero. Indeed for any \(b\in B\), all power sums of the \(M\) entries \(z_i^b\) vanish, so their elementary symmetric coefficients vanish by Newton identities, and hence every \(z_i=0\). The same argument works in characteristic \(p>M\). In particular positive-weight marked classes at such a face, even when nonzero and integrally split as additive cochains, are generically nilpotent in the actual quotient ring. They cannot be retained by evaluating at reduced characteristic-zero points.

When a single \(b\) generates the missing indices (every other \(b'\in B\) is a multiple of \(b\)), its characteristic-zero thickness is exact. The \(M\) symmetric polynomials \(G_b,G_{2b},\ldots,G_{Mb}\) generate the full ideal by Newton identities and the characteristic polynomial of the \(z_i^b\). They have degrees \(b,2b,\ldots,Mb\) and form a homogeneous system of parameters, hence a regular sequence in the symmetric polynomial ring over the field. The graded quotient has Hilbert series
\[
 \prod_{j=1}^M\frac{1-t^{bj}}{1-t^j}
 =\prod_{j=1}^M(1+t^j+\cdots+t^{(b-1)j}).
\]
Its length is \(b^M\), and the top nonzero weight is \((b-1)M(M+1)/2\). This calculation includes \(b=1\).

## Exact reduced geometric points in characteristic p

For each \(b\in B\), and for each distinct **nonzero** value \(u\) occurring among \(z_i^b\), its integer multiplicity must be divisible by \(p\). This is sufficient immediately, and necessary by the invertible Vandermonde matrix \((u^j)_{1\le j\le t}\) on the \(t\) distinct nonzero values. Zeros are unconstrained except by the total root count \(M\). This criterion permits \(p\) identical nonzero roots as a special-fiber point for any \(B\) whenever \(M\ge p\).

To isolate points not made just of such packets, reduce the original multiplicity function modulo \(p\). Let \(L\) be the lcm of the \(p\)-free parts \(b'\) of the absent indices. Within each multiplicative coset of \(\mu_L\) this is a finite vector over \(\mathbb F_p\). Its pushforward along every quotient by \(\mu_{b'}\) vanishes, because these are exactly the fibers of raising to \(b\) on nonzero roots. Over the algebraic closure, the Fourier basis diagonalizes these conditions: a surviving character must be nontrivial on **each** \(\mu_{b'}\). In particular an absent \(p\)-power forces the entire multiplicity function to be zero modulo \(p\).

## Sharp cube size for distinct prime missing axes

Suppose the absent indices are \(k\ge1\) distinct primes \(q_1,\ldots,q_k\), none equal to \(p\) (additional indices divisible by one of them do not change the constraints). On each coset, CRT identifies \(\mu_L\) with the \(k\)-dimensional grid of side lengths \(q_i\); every axis-parallel line has sum zero modulo \(p\). A nonzero such vector needs **at least \(p\,2^{k-1}\) actual nonzero roots**. To see this, fix one axis and choose any slice perpendicular to it that has a nonzero entry. The slice itself has zero line sums in every remaining direction, and supports at least \(2^{k-1}\) nonzero entries: in general a nonzero \(j\)-dimensional zero-line-sum array has at least two nonzero slices along any axis on which a nonzero line meets it, and induction gives \(2^j\). Thus at least \(2^{k-1}\) distinct fibers parallel to the fixed axis have nonzero residue multiplicities. Each contains positive integer multiplicities whose sum is a positive multiple of \(p\), costing at least \(p\). The lower bound is attained by selecting two entries in each coordinate and assigning residue multiplicities \(+1,-1\) in alternating parity on that subcube. Use actual multiplicities 1 and \(p-1\), giving \(p\,2^{k-1}\) roots, and pad with zeros to any larger \(M\).

For example, in characteristic 2 the absent axes \(3,5,7\) need exactly eight roots for a nonzero residue multiplicity function. In characteristic 5 the absent axes \(2,3,7\) need twenty (four vertices of multiplicity 1 and four of multiplicity 4). Below the corresponding threshold the only reduced points are packets with zero residue multiplicity at each nonzero root. This is a statement about reduced geometric points, not a claim that the marked cochain groups vanish, and not a comparison with the actual absolute chart.
