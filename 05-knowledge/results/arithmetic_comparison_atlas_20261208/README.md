# The arithmetic comparison atlas: four marks, and a one-prime move

This builds on the [marked arithmetic triangle](../abc_marked_arithmetic_triangles_20261208/README.md) and the repository's earlier marked-reader idea: a pair comparison must remember the frame in which it can be combined with other comparisons. No claim is made that this recovers the announced Stepanov construction.

## The basic object is a determinant with two labelled ends

For distinct points \(P_i=[v_i]\) on the projective line, put \(D_{ij}=\det(v_i,v_j)\). A change of representative multiplies all edges incident to that endpoint by the same factor. A change of the common two-dimensional frame multiplies all edges by its determinant. For four distinct labels the ratios of the three opposite-edge products are invariant under both changes. They obey
\[
 D_{12}D_{ij}-D_{1i}D_{2j}+D_{1j}D_{2i}=0.
\]
This is also an exact realization law for a nonzero skew edge table over a field: fix \(D_{12}\ne0\) and impose just these anchored relations. Then \(v_1=(1,0),v_2=(0,D_{12}),v_i=(-D_{2i}/D_{12},D_{1i})\) realize the whole table. Four-card tests with a fixed pair suffice; arbitrary signs or pair statistics do not contain those additive relations.

Normalize three distinct points to \(\infty,0,1\). Each other point has coordinate \(x\); the two independent signed opposite-product ratios can be taken to be \(x,1-x\). At a rational prime the three bad branches have valuation pairs
\[
 (j,0),\quad(0,j),\quad(-j,-j),\qquad j>0,
\]
and the good branch has \((0,0)\). They are the contacts with \(0,1,\infty\) respectively. This is the four-mark form of the three support buckets in abc: for \(x=a/c\), these are primes dividing \(a,b,c\) respectively. The same valuations give the local quadruple hierarchy through the tropical Plücker condition; see [Speyer–Sturmfels](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/AG/4-3/4_389.pdf). The relation \(x+(1-x)=1\), not the three-way branching alone, couples the views arithmetically.

## An exact decoder over Q, without the real view

From the full prime depth and branch tables for one anchored quartet, recover
\[
 U=|x|=\prod_p p^{v_p(x)},\qquad V=|1-x|=\prod_p p^{v_p(1-x)}.
\]
The signs need not be supplied: \(x=(1+U^2-V^2)/2\). To recognize data in the image, this candidate must satisfy \(|x|=U,\ |1-x|=V\), and avoid 0 and 1. Equivalently, for \(U,V>0\), require \(U+V=1\) or \(|U-V|=1\); the corresponding signs are unique. Apply this to the \(n-3\) anchored quartets, check that the decoded coordinates are distinct, and compare any other supplied cards with the determinant table they induce. This recovers the whole labelled configuration up to a single projective change. The statement is specific to full integer valuations on Q; replacing them by parity loses the magnitudes, and over a number field valuations have unit ambiguity.

Concrete incompatibility: starting at \(x=2\), change only the depth at 2 from one to two. Every local row is individually attainable, but the combined pair \((U,V)=(4,1)\) is impossible. Conversely, any fixed finite collection of primes and any finite congruence precision can miss unbounded height even with the real order known: use \(x=2+kM\), with \(M\) divisible by sufficiently high powers of those primes. The coordinates stay \(>1\), and all the specified nonarchimedean observations agree with those at 2. This is why a finite comparison dictionary cannot by itself prove a global height bound.

## Classify all moves invisible outside one prime

Let \(x,y\in(0,1)\cap\mathbb Q\) with \(x<y\). For a fixed prime \(p\), the full two-coordinate tables at every \(q\ne p\) agree **iff** there are unique \(u,v\ge1\) with
\[
 x=\frac{p^v-1}{p^{u+v}-1},\qquad y=p^u x,\qquad 1-y=p^{-v}(1-x).
\]
In fact equality outside \(p\) makes both ratios positive powers of \(p\) with possibly signed exponents. The two inequalities force opposite signs and determine \(u=\log_p(y/x)>0\) and \(v=\log_p((1-x)/(1-y))>0\). Solving the remaining sum equation gives the display, and substitution proves the converse.

So an invisible one-prime move cannot merely turn a depth knob in place. It moves between branches: before the move the \(p\)-valuation pair is \((0,v)\), afterwards it is \((u,0)\). The two reduced denominators are identical and equal to
\[
 \frac{p^{u+v}-1}{p^{\gcd(u,v)}-1},
\]
by the gcd formula for two repunits (or the Euclidean algorithm on their exponents). Permuting the three anchors gives the equivalent descriptions in the other real sectors. For example \(p=2\) with \((u,v)=(1,2)\) sends \(3/7\) to \(6/7\); \((1,5)\) sends \(31/63\) to \(62/63\). This gives a literal mechanism for the repunit ladders: 7 and 63 are denominators of one-place changes, not forbidden Hamiltonian totals in disguise. A new multiview construction can be tested against the exact relation \(x+(1-x)=1\) before attempting a height estimate.
