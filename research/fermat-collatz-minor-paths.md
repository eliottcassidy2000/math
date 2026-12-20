# The anchored minor on a single odd Collatz path

Use \(P=F_n=2^k+1,\ k=2^n,\ n\ge3\). For a positive odd integer
\(z\) write \(T(z)=(3z+1)/2^{v_2(3z+1)}\). Only residues prime
to \(P\) are used as inputs to the [height minor \(\Delta\)](fermat-height-pairing.md).
A hit is a nonzero polynomial \(\Delta(s,t)\), which supplies an
independent null vector for the one-round matrix by that theorem.
All ranks of minor tables are over \(\mathbb F_2(Y)\).
On a squarefree modulus one can just use the binary table
\(D=\Delta/Y^8\).

**FINITE-EXACT.** The same odd step
\[
                              631\longrightarrow947
\]
hits at every \(F_5,\ldots,F_{11}\). No smaller positive odd start
does. The first odd seed whose path to 1 gives full rank at all
seven indices is **27**. Four consecutive points already suffice,
\[
   27\ \to\ 41\ \to\ 31\ \to\
      \boxed{47\ \to\ 71\ \to\ 107\ \to\ 161}\ \to\ 121 .
\]
The four are \(2^{5-i}3^i-1\), \(1\le i\le4\).
They come from following the branch centered at \(-1\) from
\(31=2^5-1\). Each step on that branch multiplies the displacement
by \(3/2\). The displacement has constant projected sign zero.
The **points themselves** give all the rank.

**PROVED.** At every composite \(n\ge33\), a single positive
odd trajectory attains the full possible rank \(r-1\), where
\(r=\omega(P)\), using at most \(2(r-1)\) consecutive odd points.
If \(r\le 2+\lfloor(n+2)/2-\log_2(n+2)\rfloor\), even \(r-1\)
points suffice with any prescribed sequence of branch exponents
one and two. These are existence results with
constructed congruence conditions. No specific small seed is
claimed at an unknown index.

## Adjacent hits and their exact count

Let \(\eta\) be the local nonsquare vector and \(\lambda=\eta(3)\).
In sign coordinates the minor has radical \(\langle\lambda\rangle\)
over the coefficient field. Thus multiplying **either** input
by 2 or 3 has no effect. In particular
\[
           \Delta(z,T(z))=\Delta(3z,3z+1).                     \tag{1}
\]
This applies wherever both inputs are units. It changes the two
free labels into a single actual trajectory edge.

At squarefree \(P\), count \(z\bmod P\) with both labels units.
Set
\[
    A=\prod_{p\mid P}\frac{p-3}{2},\qquad
    B=\prod_{p\mid P}\frac{(-1)^{\lambda_p}(p-1)-2}{2},
       \qquad N=\prod_{p\mid P}(p-2).
\]
The number with a hit is **exactly**
\[
                           (2N-3A+B)/4 .                       \tag{2}
\]
Each such residue has positive odd lifts with any specified number
of removed twos at this step, by CRT. The count is independent of
the specified exponent. The same count applies to
\(D(z,2z+1)\).

To prove this, put \(x=3z\) and write the two sign vectors
\(u=\eta(x),v=\eta(x+1)\). Each pair of local bits occurs
\((p-1)/4-[u_p=v_p=0]\) times, by the
[adjacent calculation](fermat-one-round-synthesis.md#an-exact-adjacent-count-on-the-original-row).
Expand the product of these local expressions. On a subset \(I\)
of free coordinates the signed sum of
\((-1)^{u^T(1+\lambda\lambda^T)v}\), with 1 denoting the identity,
is \(2^{|I|}\) times the kernel size of the restricted matrix.
That size is two if \(\lambda_I\) has odd weight, and one otherwise.
It equals \((3-(-1)^{|\operatorname{supp}\lambda_I|})/2\).
The remaining coordinates were frozen at zero. Multiplying out
gives \((3A-B)/2\) for misses minus hits, proving (2).

For any multiplicities, restrict to units at both inputs.
Compared to two independent uniform sign vectors each local pair
has relative weight at least \(1-3/(p-2)\). By CRT and the
[anchored minor probability bound](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector),
the conditional hit fraction is at least
\[
               \left(1-\frac{3r}{4k-1}\right)
                    \frac{1-2^{1-r}}{2}.                      \tag{3}
\]
Here \(p\ge4k+1\). At a composite with \(n\ge33\) this exceeds
0.24 since \(2\le r<k/(n+2)\).
In particular the \(F_9\) diagonal obstruction causes no loss of
existence on actual edges. For an independent restriction to small
**rational** starts see the [neighbor theorem](fermat-adjacent-minor.md).

## How much of a path can be prescribed?

**PROVED with a cited character bound.** Let \(n\ge33\), put
\(L=\lfloor(n+2)/2-\log_2(n+2)\rfloor\), so \(L=12\) at 33.
Choose any \(L\) branch exponents \(e_i\in\{1,2\}\), indexing
from zero. One can prescribe **all local sign bits independently**
at all \(L+1\) consecutive points of some positive odd path
following these exponents. The same holds for shorter blocks.

Indeed write \(s_i=\sum_{j<i}e_j\). The odd values have the form
\[
             z_i=2^{-s_i}(3^i z_0+a_i),\qquad
             a_0=0,\quad a_{i+1}=3a_i+2^{s_i}.
\]
Any branch word of positive exponents selects an odd class for
\(z_0\bmod 2^{1+s_L}\). To see this, given the current odd
residue class modulo \(2^{1+s_i}\), varying its lift moves
\(z_i\) by multiples of \(2\cdot3^i\). Thus \(3z_i+1\)
can be set to \(2^{e_i}\bmod 2^{e_i+1}\) uniquely in the next
\(e_i\) free bits. The condition on oddness is independent of
all odd prime factors.

For \(j>i\), \(a_j-3^{j-i}a_i\) equals \(2^{s_i}\) times the
positive numerator obtained from the intervening branch word
with initial zero. That numerator is at most
\(4^{j-i}-3^{j-i}<4^L<4k+1\).
Thus the \(m=L+1\) linear forms in \(z_0\) have distinct roots
at every \(p\mid P\). Expand the \(m\) prescribed quadratic sign
indicators at this prime. Every nonempty product is a nonsquare
polynomial with distinct roots, so the
[Weil bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5)
gives at least
\[
                 p/2^m-(m-1)\sqrt p-m>0
\]
solutions, subtracting all roots. Here \(m<\sqrt p\) and
\(m2^m<2^{(n+2)/2}<\sqrt p\) by the choice of \(L\).
Choose each prime residue separately and impose the branch word
by CRT.

In particular \(r-1\) consecutive observations suffice for rank
\(r-1\) whenever \(r\le L+2\). Prescribe any sign vectors forming
a basis modulo the line through \(\lambda\). The minor form is
nondegenerate on that quotient, so the table has the claimed rank.
Fewer observations cannot give that rank.

There is an exact binary consequence at squarefree \(P\) for
words of at most \(L\) successive edge hits.

* At a prime the only possible word is all zeros.
* At two prime factors the possible words are exactly the words
  avoiding **101**. Indeed each edge bit is \(b_i b_{i+1}\)
  on the one-dimensional quotient. Set both endpoints of each
  desired one to one and all remaining vertices to zero.
  The only unintended ones would close a 101.
* At three or more prime factors **every word** occurs.
  The nondegenerate quotient has dimension at least two.
  Start at any nonzero vector. Pairing with it admits a nonzero
  next vector for either prescribed bit, since both fibers have
  at least two elements. Iterate and realize the signs by CRT.

These statements concern windows with unit observations. They
prescribe genuine consecutive odd steps, and the initial integer
can depend on all the prescribed data.

## A single full-rank path with arbitrarily many factors

**PROVED.** Put \(m=r-1\ge1\). Take \(2m\) successive points.
We first choose their \(2m-1\) branch exponents so that every
local prime sees at least \(m\) distinct roots of the affine
forms. This does not require the moduli to be squarefree.

For the existence proof choose the branch exponents independently
and uniformly from 1 through \(16m<2k\). The roots of the affine
forms modulo any fixed prime are
\[
         b_0=0,\qquad b_{i+1}=b_i-2^{s_i}/3^{i+1}.
\]
The first two are distinct. Conditional on the preceding exponents,
the next **newly sampled** root \(b_{i+1}\), \(i\ge1\), has
\(16m\) distinct choices via \(e_{i-1}\), since 2 has order
\(2k\) at every prime. At most \(2m\) of these choices repeat a
previous root. Thus even after conditioning on the past the chance
of repetition is at most \(1/8\). If fewer than \(m\) roots are
distinct there are at least \(m+1\) repetitions. Union bounding
over the positions and primes bounds the chance of failure by
\[
                     (m+1)2^{2m}8^{-m-1}<1.
\]
Fix a successful schedule. The branch exponent of the last step
can be chosen freely, since it does not enter the last root.

Choose a prime coordinate \(p_0\) with \(\lambda_{p_0}=1\) and
order the others as \(p_1<\dots<p_m\). At \(p_0\) choose any
initial residue avoiding the roots, fixing that column of signs.
At \(p_i\) the available sign columns on the \(2m\) rows have
affine span dimension at least \(i\). In fact select \(i\)
positions with distinct roots. A nonzero linear combination
of their bits cannot be constant away from all the roots.
Otherwise the quadratic character of a nonempty product of these
forms would have complete sum of magnitude at least \(p_i-4m\),
contradicting the Weil bound \((i-1)\sqrt{p_i}\).
Here \(p_i\ge4ki+1\) because the distinct primes are one modulo
\(4k\), \(i\le m<k/(n+2)\), and therefore
\((i-1)\sqrt{p_i}<p_i/2<p_i-4m\).

Project away \(p_0\) by adding \(\lambda_{p_i}\) times its
fixed column to column \(i\). The affine dimension is unchanged.
Choose each projected column outside the span of the preceding
\(i-1\) choices. CRT now realizes all the columns on one positive
odd trajectory, with \(z_0<2^{1+32m^2}P\). Its projected rows
span the entire quotient, so the minor table has rank \(m\).
A full-rank table is a claim about all pairs of observations.
It does not require that the successful pair be consecutive.

## When every diagonal fails, a fixed branch suffices

**PROVED.** Suppose \(P\) is composite and every diagonal minor
vanishes. Then a block of exactly \(r-1\) consecutive odd points
attains full rank with **every step removing precisely one two**.
The length is optimal and there is no restriction on \(r\).
The result holds for any one fixed positive removal exponent
throughout the block. It even applies at \(n\ge3\).

In fact all entries of \(\lambda\) must be one. If
\(\lambda_p=0\), choose a label supported at that one sign
coordinate by CRT. Its diagonal minor is
\(B(3,3)W_p(Y)\ne0\) by the
[height identity](fermat-height-pairing.md#the-measured-entries),
including with repeated prime factors.

Fix the removal exponent \(e\). At each \(p\) the affine branch
has multiplier \(3/2^e\), a nonsquare since 2 is a square.
Its order contains the full 2-part of \(p-1\), hence is at least
\(4k\). The map has a nonzero fixed point \(1/(2^e-3)\).
After subtracting it, iteration just multiplies the displacement.
The preimages of zero at times \(0,\ldots,r-2\) are therefore
distinct modulo every prime. Use the column construction above
with \(m=r-1\) rows and these \(m\) distinct roots at each prime.
It needs only \(i\) distinct roots at the \(i\)-th remaining prime,
and the bounds \(p_i\ge4ki+1,\ m<k/(n+2)\) still suffice.

Thus the obstruction to diagonal probing itself removes the
short returns that might spoil a single near-doubling branch.
For \(e=1\) the branch points have the form
\(2^{m-i}3^i u-1\), \(0\le i<m\), with \(u\) odd for a run
of exactly \(m-1\) such steps. One can impose this last oddness
in the lift by requiring the following removal exponent to be two.
The argument chooses \(u\) by CRT. The particular choice \(u=1\)
in the path from 27 is a finite observation.

## Using just one certified simple factor to force a genuine step

**PROVED.** Suppose \(P=pR\) with \(p\) prime and \(p\nmid R\).
The leading coefficient of the anchored minor is the
[projected sign pairing on the odd-exponent primes](fermat-partial-height.md),
even when some factors repeat. Write \(b=\eta_p(3)\).

* If \(b=0\), choose \(z\equiv1\bmod R\) and require \(z,3z+1\)
  both nonsquares modulo \(p\). On all other axes the two inputs
  are squares. On the selected coordinate the leading pairing is
  one.
* If \(b=1\), choose a unit \(m\bmod R\) with Jacobi sign
  \((m/R)=-1\) and \(m+3\) a unit square modulo \(R\).
  Impose \(mz\equiv1\bmod R\) and require \(z,3z+1\)
  to have opposite signs modulo \(p\).
  On the remaining axes the two signs agree, because
  \(3z+1\equiv(m+3)z\bmod R\). Thus, in odd-exponent coordinates,
  their two vectors are \(v,v+e_p\).
  The leading pairing is
  \[
    v\cdot(v+e_p)+(v\cdot\lambda)((v+e_p)\cdot\lambda)
               =\sum_{q\ne p}v_q=1
  \]
  by the prescribed Jacobi sign.

All required pairs at \(p\) exist by the local count preceding
(2). In both cases take the positive odd lift with \(z\equiv3\bmod4\)
to obtain \(T(z)=(3z+1)/2\). One may take \(z<4P\).
In the second case the search for \(m\) is a separate condition.
The two smallest useful examples in the computation are
\[
                         13+3=4^2,\qquad22+3=5^2.
\]
For \(n\ge3\), \((13/P)=1\) and \((22/P)=(-1)^{n+1}\).
Indeed modulo 13 the possible residues of \(P\) are 4 and 10,
both squares. Modulo 11 the residues for \(n\bmod4=0,1,2,3\)
are \(10,5,6,4\). Use reciprocity and \((2/P)=1\).
Thus the cofactor condition for 13 simply asks for a nonsquare
13 at \(p\), and for 22 asks for the opposite sign to
\((-1)^{n+1}\) at \(p\).

**FINITE-EXACT.** For the 19 indices in the
[partial-factor table](fermat-partial-height.md#a-two-label-displacement-test)
the following choices suffice. The checker supplies the actual
factor index and residue \(z\bmod p\) between 1 and 31.

| Condition on the other factor \(R\) | Indices |
|---|---|
| \(z=1\bmod R\) | 13, 14, 15, 16, 17, 19, 25, 27, 31, 32 |
| \(13z=1\bmod R\) | 12, 21, 23, 28, 29 |
| \(22z=1\bmod R\) | 18, 22, 26, 30 |

This gives actual Collatz edges without constructing the full
modulus in the computation. It uses a known divisor. The table
has no input for \(F_{20}\) or \(F_{24}\).

## Finite paths and reproduction

For \(F_5,\ldots,F_{11}\) the earliest positive odd starts hitting
on the very next odd step are
\[
                   15,\ 13,\ 7,\ 89,\ 17,\ 13,\ 11 .
\]
The simultaneous \(631\) hit is also the first common
\(D(z,3z+1)\) among **all** positive \(z\) with unit inputs.
The first odd \(z\) for a shared \(D(z,2z+1)\) hit is 473.
Both tests reach the same label, \(2\cdot473+1=947\).
The trajectory from 631 runs through
\[
 631,947,1421,533,25,19,29,11,17,13,5,1 .
\]
Read in index order from 5 through 11, its first three edge words
are 1111111, 0101010, 0101010. At \(F_9\) the edges
\(19\to29\) and \(17\to13\) hit as well. The first two labels
13 and 17 from the [off-diagonal test](fermat-height-labels.md)
therefore occur in reverse order on the same trajectory.

For the path from 27, the four consecutive labels
\(47,71,107,161\) have table ranks \(1,1,1,1,2,3,4\).
Four labels are necessary since the last rank is four.
Testing only edges would lose information here. At \(F_5,F_8\)
only the point 107 in the four-point block has nonzero projection,
so the rank is visible at its diagonal. At \(F_9\) the three
points \(71,107,161\) project to the three distinct nonzero
vectors, so each pair of different ones hits and no diagonal does.

Run the [checker](../04-computation/experiments/fermat_collatz_minor_paths.py)
with PARI/GP installed. It certifies the input factors, checks
the complete terminating trajectories of the odd starts through 27,
tests the simultaneous cutoffs, constructs the partial lifts, and
checks the root-separation bound on all 4096 branch words of length
12. Formula (2) is independently checked on the auxiliary moduli
\(17,\ 17\cdot97,\ 17\cdot41\cdot113\), with 0, 360 and
24,288 hits.

    python3 -B 04-computation/experiments/fermat_collatz_minor_paths.py

**OPEN.** The rank and word realizations assume the presence of
enough prime coordinates. Even the exact density (2) becomes zero
at a prime. The finite seeds and the two cofactor choices do not
prove a hit at every \(n\ge33\), or any statement about convergence
of arbitrary Collatz trajectories.
