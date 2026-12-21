# Equal orbit sizes, different marked Heisenberg actions at wild exponent four

[Euler's ambient calculation](https://github.com/eliottcassidy2000/math/blob/98aaaa4737d7fcb5863dec217ae834fae7b17796/research/euler-hodge-d4-ambient-marked-line-orbits.md) gives the full unital automorphism group of \(B=(\mathbb Z/9)[t]/(t^3+3,t^5)\): the order-27 Heisenberg group acts by
\[
\phi_{b,c,e}(t)=t+bt^2+3c+3et,\qquad b,c,e\in\mathbb F_3.
\]
It fixes both Gauss gluing lines pointwise. But fixing the line does **not** imply that the induced action on the units modulo that line is trivial. Both quotient actions are faithful, and both have orbit sizes \(9,9,3,3,1,1,1\). Nevertheless the two actions are inequivalent as sets with the **same named ambient group**: the automorphism \(t\mapsto t+t^2\) fixes nine points on one quotient and three on the other.

## Generator images

Use \(g=1+t,\ h=1+t^2,\ k=1+3\). The principal ambient group is \(C_9\times C_3\times C_3\) on \(g,h,k\), since \(g^3=1+3(t-1)\) and the generators successively fill the depth filtration. For the [two marked lines](https://github.com/eliottcassidy2000/math/blob/d08cebcc9760b49ad73e3ac2cb36b1f2a40f5834/research/gauss-hodge-wild-d4-marked-embedding-two-lines.md) the relations are respectively \(g^3=1\) and \(k=g^3\). Set \(D=\binom b2\) in \(\mathbb F_3\), where \(2\) is invertible. A direct multiplication with \(3t^2=0\) and \(t^3=-3\) gives
\[
\begin{split}
\phi(g)&=g\,h^b\,k^{e+D}(g^3)^{e-b-c+D},\\
\phi(h)&=h\,k^{-2b+2c-b^2}(g^3)^{2c-b^2},\\
\phi(k)&=k.
\end{split}
\]
For instance \(\phi(g)/g=1+bt^2+3(b+c)+3(e-b-c)t\); the \(D\) term is the cross term in \(h^b\). These identities were checked in all 27 ambient substitutions by multiplication in the three displayed basis coordinates.

In the cyclic case, use the exponents of \(g,h,k\) as three \(\mathbb F_3\)-digits \((x,y,z)\). In the noncyclic case write an element \(g^{x+3z}h^y\) with \(x,y,z\in\mathbb F_3\) and \(x\) represented by \(0,1,2\). The group operation on the digits need not agree across the two cases. The actions, however, each have the digit form
\[
(x,y,z)\longmapsto(x,\ y+b x,\ z+A x+C y)
\]
with
\[
(A,C)=
\begin{cases}
(e+D,\ -2b+2c-b^2),&\text{cyclic},\\
(2e-b-c+2D,\ -2b+4c-2b^2),&\text{noncyclic}.
\end{cases}
\]
In either case, as \(b,c,e\) vary all 27 upper-triangular unipotent digit maps occur exactly once. For \(x\ne0\) there is one orbit of size nine for each value of \(x\); for \(x=0,y\ne0\) there is one orbit of size three for each value of \(y\); the three remaining points are fixed. But for \(b=1,c=e=0\), \(C=0\) in the cyclic case and \(C=2\) in the noncyclic case. On the fixed depth-two plane \(x=0\), the same ambient map therefore fixes the whole plane in the cyclic case and just its deepest line in the noncyclic case. Fixed-point counts for a named element are invariant under equivariant bijections; unmarked orbit sizes alone are insufficient.

## A genuine tournament occurrence of the abstract group

In the Paley tournament on \(\mathbb F_{27}\), take translations by \(W=\ker\operatorname{Tr}_{\mathbb F_{27}/\mathbb F_3}\), together with Frobenius \(F:x\mapsto x^3\). Both preserve orientation. Since \(F-1\) on the three-dimensional field has one Jordan block of length three (its fixed space is \(\mathbb F_3\)), \(W=\ker(F-1)^2\) is a two-dimensional plane and \(F\) acts on it by a nontrivial transvection. The subgroup \(W\rtimes\langle F\rangle\) is therefore the same abstract Heisenberg group of order 27 and exponent three. But its vertex arcs see a different permutation representation: its three orbits on vertices are the three cosets of \(W\), each of size nine. The trace-zero subspace, not the number 27 alone, gives the group identification. None of the unit actions is the Paley vertex action or a geometric cycle action.
