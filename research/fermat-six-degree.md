# Four Boolean coefficients isolate the 13-hit pair at the next rung

**FINITE-EXACT.** Take $P=F_6=2^{64}+1$. For any binary
rotation- and tripling-invariant $Y$, let $C_I(Y)$ be the coefficient
of the monomial using every bit of $x=r-1$ except the sites in $I$,
numbered from bit zero. The [marked pairing](fermat-marked-cycles.md)
is exactly
$$
     \boxed{\langle Y,e\rangle =
       C_{0,2,57}(Y)+C_{0,5,35}(Y)+C_{0,1,22}(Y)+C_{0,7,23}(Y).}
$$
Four terms are necessary if using only coefficients of degree at
least 61. The [earlier certificate at $F_5$](fermat-marked-subtrace.md#a-five-coefficient-certificate)
used five coefficients of degree 29, shortened to two by [the face formula](fermat-affine-mark-face.md). Here the minimum spatial
degree of a successful invariant is **61**. Of the $2^{28}$
successful functions, exactly half have degree 61 and half have
degree 62. The only nonconstant invariants below degree 61
are the unit and nonunit indicators, both of degree 60.

## The 29 coordinates

Write $P=pq$ with $p=67280421310721$, $q=274177$, and use
the [certified orders](fermat-two-thirteens.md#the-labels-on-the-odd-pair)
and the [Fourier labeling](fermat-thirteen-fourier.md#the-two-coordinates).
For $q\nmid r$, define the label $i=2j+s$ by
$$
      r^{(q-1)/7}=2009^j,\qquad r^{(q-1)/2}=(-1)^s\pmod q,
         \quad 0\le j<7,\qquad 0\le s<2.
$$
Order the cycle indicators as $U_0,\ldots,U_{13}$ on units
by this label, then $V_0,\ldots,V_{13}$ on multiples of $p$
by this same label of $r$, then $W$ on multiples of $q$.
Only nonzero residues are used.

The unit classes are the fourteen cycles of the two thirteens
calculation. On the multiples of $p$, the group generated
by 2 and 3 modulo $q$ has order
$\operatorname{lcm}(128,(q-1)/56)=(q-1)/14$, so the same labels
give fourteen cycles. On multiples of $q$, tripling already
generates the units modulo $p$. Thus there are 29 independent
cycle values. Put the first value in the least significant bit.
The odd mark pairing selects precisely $U_2,U_3$, giving the
row $\mathtt{0xc}$. The four coefficient rows above are
$$
 \mathtt{0x7eb902f},\quad \mathtt{0x1ad85504},\quad
 \mathtt{0x19e5fd31},\quad \mathtt{0x4d63816}.
$$
Their XOR is the required row.

## Computing coefficients without enumerating the long cycles

The coefficient $C_I$ sums over the face where all bits in $I$
are zero. Modulo the small prime $q$, the parity distribution
of $r$ over the face is the cyclic polynomial
$$
                    Z\prod_{a\notin I}(1+Z^{2^a})
                      \bmod (Z^q-1)
$$
over the binary field. The checker uses one cyclic shift and
XOR per free bit. Read the nonzero positions by their labels.
This gives $C_I(U_i)+C_I(V_i)$ for each $i$. To obtain
$C_I(V_i)$ separately, check the $q-1$ numbers $pt-1$ for
$1\le t<q$ by intersecting their masks of zero bits. The
remaining bit $C_I(W)$ follows from the even size of the face.

As in the [two-omission formula](fermat-marked-subtrace.md#high-degree-coefficients-of-the-invariant),
the top two degrees vanish. The only nonzero row in degree
62 is the indicator of the fourteen $V_i$ coordinates, for
two omitted positions at odd distance. Indeed only these
cycles have an odd number of rotation classes.

For three omitted positions it suffices to use $0,i,j$ with
$0<i<j<64$ and $i\le\min(j-i,64-j)$, placing a smallest cyclic
gap first, and allow adding the degree-62 row. Signed rotation
changes the fixed face bits by constants and rotates their
positions. Flipping a fixed bit adds the row with that position
freed. Thus the allowed extra row covers all the changes.
Including zero and the degree-62 row, this gives a superset
of 652 distinct rows. Its rank is 27 since the extra sums do
not change the span. No sum of three members, even with
repetitions, is $\mathtt{0xc}$.

The kernel is therefore two-dimensional. Every row annihilates
the constant function and the unit indicator. On the latter,
$C_{0,1,8,17}=1$, giving degree 60. Finally the pairing and
the nonzero degree-62 row are independent, giving the equal
split of successful functions claimed above.

Run `python3 -B 04-computation/experiments/fermat_six_degree.py`.
The [checker](../04-computation/experiments/fermat_six_degree.py)
uses the displayed prime and order data. It verifies the four
rows and their minimality in the stated range, the rank and
the degree-60 example. No bound at an unknown rung follows
from this finite computation.
