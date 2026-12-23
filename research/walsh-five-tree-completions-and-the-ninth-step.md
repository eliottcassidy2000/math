# Eight tree fibers in the normalized connected Walsh matrix

**PROVED with finite-exact input at order five.** The normalized integer
matrix itself gives a partition of its 32 binary column dependencies
into eight sets of four. The dependency zero lies in the set singled out
by the only odd-edge graph. On using the dependencies as coordinate
names, deleting zero destroys precisely the five-frame indexed by that
graph. This gives a marked comparison between the last bit in the
converse-fixed subgroup extension and the last alternating section at
dimensions 31 and 32. The two quantities use different primes.

The inputs are the [connected primitive calculation](tournament-lyndon-even-graph-primitives.md),
[Theorem 1 on five-frames](quillen-five-frames-and-binary-matrix-ranks.md)
and the [one-flip calculation](square-sum-fifteen-eight-nine-torsion.md).
Use the [displayed normalized matrix](eight-binary-tilings-and-chess-lattices.md),
in the same order, and count rows and columns from zero. Write
\[
 M=C_5,\qquad
 (P,S,F,a,b,c,d,e)=(58,15,29,62,63,126,221,495).
\]
These names mean the path, star, and fork trees on five vertices, then
the five connected supports with cycles. Normalization divides all raw
entries by 16. The binary reduction has 34 ones. The 39 readings on an
eight by eight chessboard below count independent functionals, not the
ones in this matrix.

## Where the ninth two enters

For a unit minor \(B\), permute its rows and columns to the start in
the indicated order. Subtract the corresponding linear combinations
to clear the pivot columns and rows. This gives the unimodular block
\(B\) and the Schur complement \(D-CB^{-1}A\) in the usual block order
\(\left(\begin{smallmatrix}B&A\\C&D\end{smallmatrix}\right)\).
Use rows \(0,2,3\) and all three tree columns. The remainder is twice
\[
 U=\begin{pmatrix}
 -2&0&0&0&0\\
 -3&-1&-1&3&-1\\
 3&-3&1&0&0\\
 0&-2&0&1&-1\\
 -2&-4&-2&4&-2
 \end{pmatrix}.
\]
In \(U\) use rows \(2,3\) and columns \(2,3\), again a unit minor.
This time the remainder is twice
\[
 B'=\begin{pmatrix}-1&0&0\\0&1&1\\2&-1&1\end{pmatrix}.
\]
Clear the first column. The last two columns now carry multiplication
by \(1-i\) in the basis \(1,i\) of \(\mathbf Z[i]\). Consequently
\[
 M\sim_{\mathbf Z} I_3\oplus2I_2\oplus (4)\oplus
              4\begin{pmatrix}1&1\\-1&1\end{pmatrix}.
\]
The first halving costs five twos, the second three and the Gaussian
norm one. Tracking signs in the stated order gives
\(\det M=2^5\,2^3 N(1-i)=512\).
The last block before scaling has a unit entry and determinant two.
The complete Smith diagonal is \(1,1,1,2,2,4,4,8\).
The Gaussian presentation uses chosen pivots. Its invariant content
is the successive loss of five, three and one binary dimensions.

## The graph coordinates retain the five-frame labels

Keep both groups
\[
 A=\mathbf Z^8/M^\top\mathbf Z^8,\qquad
 T=\mathbf Z^8/M\mathbf Z^8,\qquad
 \langle z,t\rangle=z^\top M^{-1}t\pmod{\mathbf Z}.
\]
Thus \(A\) has graph generators and \(T\) tournament row generators.
This is a perfect pairing by the two defining lattices. Write \(W_j\)
for the mod-two reductions of all solutions of \(Mx=0\bmod 2^j\).
They are the binary characters on \(A\) lifting to that modulus.
Equivalently \(W_j\) is dual to \(2^{j-1}A/2^j A\). A lift evaluated
at \(2^{j-1}z\) yields \(2^{j-1}\) times the original bit on \(z\),
and the Smith coordinates show that all characters there occur.

Represent a dependency by its last five bits \(x=(a,b,c,d,e)\).
The three tree bits, in order, are forced to be
\[
                  f(x)=(c+d,e,b+c+e).
\]
This follows from the tree pivot rows. The first halving shows all
32 choices work. The kernel of \(U\bmod2\) gives the second line below.
For the next step the free coordinates \(a,b,e\) must be in the
kernel of \(B'\bmod2\), so \(a=0,b=e\). This yields exactly
\[
 W_1=\mathbf F_2^5,\qquad
 W_2=\{a+b+c=d+e=0\},\qquad
 W_3=\langle01111\rangle,\qquad W_4=0.
\]
These are nested character spaces, distinguished from three separate
copies of the associated graded pieces.

The restriction \(f:W_2\to\mathbf F_2^3\) is bijective by substitution.
Thus each tree label has four completions and exactly one of them
lifts modulo four. In particular \(W_1=\ker f\oplus W_2\). The labels
of the five coordinate units of \(W_1\), in order, are
\[
                 000,\ 001,\ 101,\ 100,\ 011.
\]
The remaining labels \(010,110,111\) form a basis and therefore give
three distinguished lifts in \(W_2\). Assign the eight labels to
these five plus three basis elements in the two separate graded
pieces. The last piece \(W_3\) has a unique nonzero element. This
uses the distinction between trees and cyclic graphs throughout.
In particular \(000\) labels the unit of \(a\), the unique odd-edge
support, and is also the fiber in which the all-zero vector occurs.

## Converse, two different hyperplanes and a common quarter turn

Use \(e_i\) on the graph side with subscripts given by column names.
For checking orders and pairings, three rows of \(8M^{-1}\) modulo
eight are
\[
 S=(1,6,7,7,3,1,3,3),\qquad a=(2,6,0,0,0,0,0,0),\qquad
 d=(1,6,7,7,3,1,7,7).
\]
Put \(\tau=2e_a,\ g=e_d-e_S\). Both have exact order two and they
are independent. The characters
\[
                 \lambda(z)=z_a,\qquad \mu(z)=z_P+z_d\pmod2
\]
are the completions of the \(a,d\) units respectively. Converse
negates just \(e_a\), so \(Rz=z+\lambda(z)\tau\). This descends
because the \(a\)-column is even and \(4e_a=0\). It follows that
\[
          A^R=\ker\lambda,\qquad |A^R|=256,\qquad |A|=512 .
\]
The only lost character on restriction is the first-layer unit
labeled \(000\). In detail, \(\lambda\notin W_2\) means it detects
an element of order two by the Smith form. Such an element splits
off the quotient. Also \(2A^R=2A\), so the deeper layers agree.

Define \(Jz=z+\lambda(z)g+\mu(z)\tau\).
Of the four evaluations of the two bits on \(g,\tau\) only
\(\mu(g)=1\) is nonzero. Hence \(J^2=R\), giving exact order four.
On the tournament side \(\tau,g\) detect respectively
\[
            \xi(t)=t_0+t_1,\qquad \ell(t)=t_6+t_7\bmod2,
\]
where a one in the pairing means \(1/2\bmod1\). The first kernel
is the converse-fixed subgroup of \(T\), the second the one-flip
subgroup of the nine-path mask 8. They are distinct of order
256 and intersect in order 128. The turn interchanges \(g,g+\tau\)
and fixes \(\tau\). In particular it carries the one-flip test to
the sum of the two tests.

In fact this is exactly the adjoint of the turn in the
[flip construction](square-sum-fifteen-eight-nine-torsion.md).
There \(v=(0,2,3,2,4,3,3,3)^\top\) and \(w=e_6-e_4\) in row
coordinates. Pairing against \(v,w\) gives \(\lambda,\mu\)
respectively by multiplication. Thus
\[
        \langle Jz,t\rangle
          =\langle z,t+\xi(t)w+\ell(t)v\rangle .
\]
The [Haar construction](eight-binary-tilings-and-chess-lattices.md)
gives another square root. A square root need not be unique.

## The same eight blocks at 31 and 32

On \(W_1\) pullback by \(J\) changes \(a\) to \(a+d+e\) and preserves
the other bits. This is because \(\tau\in 2A\) and a completed
character takes the value \(d+e\) on \(g\). It fixes \(W_2\) pointwise.
On every tree fiber exactly two of the four completions have
\(d+e=1\), since this functional is nonzero on \(\ker f\).
It follows that the turn induces one transposition in every fiber.
It loses order on passing to binary characters.

Form **the free binary space on the 32 names** in \(W_1\). This is
not the five-dimensional space in which the names were found.
Take the subspace on the 31 nonzero names. In each complete fiber
the four basis vectors and their sum have exactly one dependence,
so any even permutation of the five extends faithfully and linearly.
On 32 names there are eight internal copies of \(A_5\). On 31
there are seven and a spare three-space. For one outer copy permute
the five fibers given by translating the five unit labels by \(111\).
None of those is \(000\). Identify all fibers by translation by
their unique representatives in \(W_2\), so that the outer action
even commutes with the induced turn.

On 32 names first remove the \(000\) factor, then the outer factor,
then the remaining internal factors one at a time. On 31 start
with removal of the outer factor. At each stage the remaining
subgroup is normal in the preceding one with quotient \(A_5\).
Adjoin all translations at every stage to ensure transitive kernels
and faithful actions on the whole affine space. All stages are
normalized by the induced turn. The eight internal steps are marked
by the five plus three characters described above, the outer step
by the remaining one. The missing step is precisely the \(000\)
step. Both chains are maximal because
\[
 \sum_{i=1}^d v_5(2^i-1)
   =\lfloor d/4\rfloor+\lfloor d/20\rfloor
           \quad (d=31,32)
\]
bounds the number of sections by the group order. This is 8 then 9.
The extra five occurs in \(2^{32}-1\), equivalently in
\(|K_{63}(\mathbf F_2)|\) by the [Quillen computation cited here](quillen-five-frames-and-binary-matrix-ranks.md).
The second five from dimension 20 was already present.

This comparison specifies the added step on both sides. It is not
an identification of a simple quotient with a binary bit. The choice
of an outer five-set is extra data. Indeed neither torsion group
admits an automorphism of order five, by the invariant flag of
dimensions \(2,2,1\) in the cited Haar calculation.

## Reading the nine bits on a chessboard

Use the [four-line kernel divided by the sixteen knight neighborhoods](eight-binary-tilings-and-chess-lattices.md).
Its coordinates are five row and five column sums \(r,s\) of the
residual five by five array, with common total. Label the two axes
in order \(a,b,c,d,e\). Put \(h=r+s,\ \eta=h_d+h_e\) and let \(u_i\)
denote a binary coordinate unit. There is a marked linear bijection
\[
 (r,s)\longmapsto
 \big(r,\ h+\eta(u_a+u_d),\ \eta(01111)\big)
       \ \in W_1\oplus W_2\oplus W_3 .
\]
Indeed \(h\) has even weight and the correction makes both blocks
of lengths three and two even. Recover \(\eta\) from the last
piece, undo the correction, then set \(s=h+r\). The hyperplane
\(r_a=0\) omits the same marked first-layer coordinate.
This is an identification with graded binary data. It requires
the axis order and a choice of correction. It cannot intertwine
the physical quarter turn with this pullback on the graded pieces.
The former squares to reversing both five-bit lists, nontrivial
even with common total, while the latter squares to the identity.

## Reproduction

The [checker](../04-computation/experiments/walsh_five_tree_completions_and_the_ninth_step.py)
rebuilds the matrix, checks the two pivot steps, obtains all
characters independently via the adjugate, and tests the turns,
fibers and all 512 chess coordinates. For the character check
the 512 distinct combinations of columns modulo eight
from \(8M^{-1}\) exhaust the kernel by the Smith diagonal.
Taking divisible vectors and dividing gives the lower moduli.

    python3 -B 04-computation/experiments/walsh_five_tree_completions_and_the_ninth_step.py
    python3 -OB 04-computation/experiments/walsh_five_tree_completions_and_the_ninth_step.py
