# Flexible triangle endpoints and a uniform bound on the integer quotient

**PROVED.** There is an absolute \(\delta>0\) with the following property.
For every large real \(X\), every \(1\le M\le X^\delta\), and every
\(R\bmod M\) represented by an odd integer that is two modulo three,
there are strong tournaments with ordinary counts
\[
             L,\ L+2,\qquad L=R\bmod M,\quad L=2\bmod3,
             \qquad |L-X|\ll X^{2/5}.
\]
One can put both strictly above \(X\), or both strictly below.
The constant in the distance is **independent of the modulus**.
Each pair shares an induced one-apex parent with a transitive chain.
The edit deletes at most two vertices and inserts at most two.
Order is \(O(\log X)\).

For any prescribed prime \(p>3\), target the lower count if
\(p\equiv2\bmod3\), otherwise the upper. At large \(p\) this gives
\[
             p+\operatorname{lcm}(6,M)j,\qquad
             0<|j|\ll p^{2/5}/M
\]
with either sign. Increasing \(M\) genuinely shortens the quotient
bound. The exponent \(\delta\) here is small and ineffective in practice.
This proof does not force \(j=0\). Chan–Pak remains **OPEN**.

## One triangle at either end

The [two-triangle construction](chan-pak-binary-collapse-of-triangle-blocks.md)
ties two prefixes by \(5P=3Q\). With just one triangle, the absolute
slopes are equal. A few short prefixes now suffice at every real scale.

Write \(G(b)\) for the count on the transitive chain with an apex beating
the one sites of \(b\). Write \(\bar b\) for reverse complement.
Replace a two-bit substring 01 or 10 by a directed triangle with
respectively one or two apex wins, keeping all comparisons between
ordinary blocks forward. Let \(P\) be the integer of the preceding
bits, \(I=P\bmod2\), and \(J\) indicate a zero immediately after the
replacement. By the binary collapse formula (2) in that construction
the ordinary counts are \(3G(b)+K\), where
\[
              K(01)=3P+2-I-2J,\qquad
              K(10)=-3P-4+I+2J .
\]
This includes all crossing cycles, even for a uniform exterior.
The prefix may be empty. The resulting count cannot be computed by
simply contracting a triangle as a contiguous visit.

Use the following table. The word \(b\) starts with the left string,
and \(\bar b\) starts with the right one. The strings are disjoint
in the underlying word. Parentheses indicate the two-bit replacements
in the respective readings. Reverse all arcs and the chain order of
the second reading to recover the identical parent on the original
names. This preserves the count.

| left | right | two corrections | open product range |
|---|---|---|---|
| (10)1 | (10)0 | \(-4,-2\) | \((5/16,15/32)\) |
| 1(01)0 | 1(01)1 | \(2,4\) | \((55/128,33/64)\) |
| 10(01)1 | 11(01)1 | \(8,10\) | \((513/1024,35/64)\) |
| (01)1 | 1(01)1 | \(2,4\) | \((33/64,3/4)\) |

For example, the third row uses prefixes 2 and 3. Its corrections
are 8 and 10. Every lower correction is two modulo three.
In the last row discard the leading zero of \(b\) in the **parent**.
It is an isolated source component. Keep it in the first replacement,
where it is now part of the triangle. Discard the corresponding
terminal one of \(\bar b\) in the second replacement, where it is
still a sink component. There the preceding bit is zero.
In the first three rows either replacement adds one site to the
parent. In the last row the first adds two and the second adds one.
Indeed an oriented edge of the triangle realizes the replaced pair,
or one beaten triangle vertex realizes the surviving one in the
last row. Each parent is strong after the specified deletion.
Each enlarged board is strong since its first ordinary block is
reachable from the apex and its last returns to the apex, with
each triangle itself strong.

## Getting the real scale without locking the middle bits

Ignore the leading zero when reading numerical addresses. Write the
remaining word as \(U\,\bar V\), where \(U,V\) are unpadded positive
binary integers of bit lengths \(k,l\). Write
\(F(V)=\nu(\bar V)/2^l\), with \(\nu\) the binary value and reversal
using all \(l\) places. Set
\[
               x=U+F(V),\quad y=V+F(U).
\]
Then \(G=xy+O(k+l)\). In fact \(xy\) is the product of the two
word values divided by \(2^{k+l}\). In the expansion, forward
inversions have weights \(2^{d-1}\) at separation \(d\), backward
terms sum to \(O(k+l)\), and the adjacency bonus also costs \(O(k+l)\).
See [the two recursions](chan-pak-two-recursions-and-exact-counts.md).

The product ranges multiply the two open binary prefix intervals
for \(U/2^k,V/2^l\). For example the first row gives
\((5/8,6/8)(4/8,5/8)\). They cover \([1/3,2/3]\) with interior
slack. Let \(Y=X/3\). Take \(n\) with \(Y/2^n\in[1/3,2/3]\).
We can choose \(k+l=n,\ |k-l|\le1\) and positive odd **digit reversals**
\(A,B\) of a common length \(d\), so that the tangent addresses
\[
          U_*=\sqrt{BY/A},\qquad V_*=\sqrt{AY/B}
\]
are strictly inside the required scaled intervals with uniform
relative margins, using only a finite menu of \(A,B\).

Indeed write the normalized target as \(uv\) in one such product.
If \(n\) is odd choose \(l-k=\pm1\) so that
\(2^{l-k}v/u\in(1/2,2)\), perturbing \(u,v\) at fixed product
to avoid equality of the mantissas. If \(n\) is even use \(l=k\).
The ratios \(A/B\) of such reversals are dense in \((1/2,2)\).
Prescribe the leading bits of \(A\) and \(B\) independently,
hence the opposite trailing bits, using sufficient length.
Approximating the desired ratio accurately gives the two strict
inclusions by continuity. Take finite subcovers of the compact
target interval for each parity. This proves the uniform assertion.

Let \(D=2^r\asymp X^{1/10}\). Reserve the lowest \(r\) bits of each
limb. At a selected offset \(i\) from the low end reserve a slot
of \(d\) bits in each limb. Its bit \(z_i\) writes
\[
          (U_i,V_i)=(Bz_i,A(1-z_i))
\]
in these slots, with all other low bits fixed. Use disjoint slots.
Changing one adds \(B2^i\) to \(U\) and subtracts \(A2^i\) from
\(V\), while adding \(B2^{-i-d}\) to \(F(V)\) and subtracting
\(A2^{-i-d}\) from \(F(U)\). Thus **both** \(AU+BV\) and
\(AF(V)+BF(U)\) are exactly invariant. This second cancellation
is the reason for using digit reversals.

Initialize slots to zero. With low residues \(U_0,V_0\), let \(C\)
be \(AF(V)+BF(U)\) evaluated using only the first \(r\) fractional
places. The omitted part is \(O(1/D)\). Put \(g=\gcd(A,B)\).
Choose the first
\[
       T\in AU_0+BV_0+C+Dg\mathbf Z,\qquad T\ge2\sqrt{ABY}.
\]
Set \(S=\sqrt{T^2-4ABY}\ll X^{1/4}\sqrt D\).
The solutions of \(AU+BV=T-C\) with the low residues prescribed
exist and the values of \(AU-BV\) progress by \(2DAB/g\).
Choose one with \(AU-BV=S+O(D)\). Both addresses are then
\(o(\sqrt X)\) from the tangent addresses and so have the
required leading bits. The estimates hold under all slot changes.
Consequently
\[
 Ax+By=T+O(1/D),\qquad Ax-By=S+O(D),\qquad
 |xy-Y|\ll \sqrt X/D+ X^{1/4}D^{3/2}+D^2\ll X^{2/5}.
\]
This follows by subtracting the squares. The distance estimate for
\(L\) is uniform over all the free bits.

## A free-slot lemma at every modulus

Let \(Z=(G-1)/2\). For each fixed reversed pair \(A,B\), at most
\(C_{A,B}\log(2M)\) low places suffice to prescribe \(Z\bmod M\),
uniformly in the high bits. The placement and fixed low bits are
chosen **before** the high addresses. Only the settings are chosen
afterwards.

Index \(U\) by distance from the seam, starting at zero. The
matching sites on the right belong to \(\bar V\). In reading
order each variable writes the same positive mask \(B\) in both
halves, in the sense that its occupied-bit changes are that mask.
On the right the initial pattern can have other fixed ones.
Leave the first \(e+2d+6\) sites from the seam fixed in each half,
where \(M=2^e m\) with \(m\) odd. For two slots separated by
\(\Delta\ge d\) the mixed coefficient of \(Z\) modulo \(2^e\) is
\[
                  -AB\,2^{\Delta-d}-[\Delta=d].             \tag{5}
\]
Indeed the two same-side contributions in \(G\) each equal
\(-AB\,2^{\Delta-d}\), plus the distance-one bonus when
the masks touch. All cross-seam terms vanish modulo \(2^{e+1}\)
in \(G\). The integer polynomial for \(Z\) exists since all
values of \(G\) are odd.

For \(i<j\) the exact mixed coefficient in \(Z\) is
\[
           -AB(2^{-d-i}+2^i)2^j-[j-i=d].                   \tag{6}
\]
In fact each of the two opposite-side terms in \(G\) contributes
\(-AB\,2^{i+j}\), as the masks read from the seam outward are
\(B\) and \(A\). Formulas (5) and (6) permit arbitrary unary terms.

Use independent random blocks of slots, separating blocks from each
other and both ends by \(e+2d+6\) fixed sites in each limb. For an odd
character of order \(t\mid m\), carry the running sum of
\(a_i=-AB(2^{-d-i}+2^i)z_i\bmod t\), processing blocks with increasing
offsets. For a block write \(a=\sum a_i,\ c=\sum2^i z_i\).
Its mixed interaction with all earlier blocks is \(xc\), for
running sum \(x\). Carry also the dyadic total modulo \(2^e\),
where the variable contributions of separate blocks simply add.
In particular, for a primitive \(e_t(hz)=\exp(2\pi\mathrm i hz/t)\),
Fourier transformation of the dyadic coordinate yields matrices
\[
 K_{x,y}=\mathbb E[{\bf1}_{y=x+a}\ e_t(h(W+xc))\,\rho(W)].
\]
Here \(W\) is the integer block contribution, including fixed
interactions, and \(\rho\) is any dyadic character. Norms are
Euclidean operator norms. Each matrix has norm at most one,
by averaging phased permutations.

### Dyadic end blocks

For any fixed \(\epsilon>0\), two independent copies, one at either
end, can each have block contribution modulo \(2^e\) pointwise
within \(\epsilon/2^e\) of uniform. Take empty blocks if \(e=0\).
For conductor two, devote an isolated slot to changing \(Z\bmod2\).
Its mixed coefficients are even by (5). Its linear coefficient can
be made odd by choosing the fixed \(U\) bit two sites below the slot,
since the distance-two coefficient in \(Z\) is \(-1\) and every
other affected distance exceeds two. This choice is independent
of high bits.

Here is a schedule also used below for every bounded odd order
\(t\ge1\). For each dyadic conductor \(2^s,\ 2\le s\le e\), we
want at least \(C(e+1)\) disjoint pairs at distance
\(\Delta=s+d-1\) in a common set of \(d\)-bit slots, all with
mutually separated starts at distance at least \(d+1\).
A schedule of length \(O_{d,C}(e+1)\) exists. Take a trial interval
of \(N\) offsets with \(N\ge4(e+d+1)\). Keep a fair-bit one
only when all its neighbors within distance \(d\) are zero.
Each legal internal pair has probability at least \(2^{-4d-2}\).
The variance of the number of retained pairs for a fixed distance
is \(O_d(N)\) since only \(O_d(1)\) other pairs have overlapping
bit tests per pair. Chebyshev's inequality and the union bound give
the claim for \(N\) a sufficiently large multiple of \(e+1\),
extracting disjoint pairs greedily at cost at most a factor three.

For the dyadic end blocks take \(t=1\). At conductor \(2^s\)
condition on all settings outside the selected pairs. Regard the
lower slots as rows and the upper ones as columns, ordered by
increasing lower offset. By (5), every row has mixed phase
\(-1\) against its matching column and trivial phase against
every later column. Thus the matrix on the \(k\) row bits and
\(k\) column bits has orthogonal rows. For distinct row settings
use the **last** differing bit and sum over its column.
Averaging over both sets of bits has modulus at most \(2^{-k/2}\),
by Cauchy–Schwarz, even with arbitrary row-only and column-only
phases. This beats \(\epsilon 2^{-e}\) by choosing \(C\) large
enough. Fourier inversion proves the end-block assertion.

### Large odd orders

Use blocks of fair bits at step \(g'=d+1\), with \(O_d(\log(2m))\)
sites per block. For sufficiently large odd \(t\mid m\), two
independent draws in one such block satisfy
\[
                         \Pr((a,c)=(a',c'))\le t^{-3/2}.
\]
Here are details to account for the step and both potentially
nonunit masks. Put \(b_0=2^{g'}\) and first use the moments
\(p=\sum z_i2^i,\ q=\sum z_i2^{-i}\). Copy the impulse argument
in [the short-run estimate](chan-pak-short-run-addresses-and-quotients.md)
with ratio \(b_0\). For a Fourier frequency \(u,v\bmod t\), center
the successive phases \((u2^i+v2^{-i})/t\) as \(x_j\) in
\((-1/2,1/2)\). Retain the first
\(L=3+\lfloor\log_{b_0}((b_0+1)t)\rfloor\) in a chunk with
\(3+\lfloor\log_{b_0}((b_0+1)m)\rfloor\) slots. The impulses
\(b_0x_{j+2}-(b_0^2+1)x_{j+1}+b_0x_j\) are integers.
They determine the frequency with multiplicity at most \(b_0^2-1\).
Indeed for equal impulses the integers \(y_j=t(x_j-x_j')\) have
\(b_0y_{j+1}-y_j\) growing by factor \(b_0\) and
\(y_{j+1}-b_0y_j\) shrinking by it. Both vanish by the length
and the bound \(|y_j|<t\). Two consecutive equal phases then
determine \(u,v\) up to a kernel of size at most \(b_0^2-1\).

The squared Fourier coefficient \(F\) of a chunk is the product
of \(\cos^2(\pi x_j)\) over all slots. Use
\(\cos^2(\pi x)\le e^{-\pi^2x^2}\) on the centered interval and
the impulse operator norm bound \((b_0+1)^2\). For a sufficiently
large fixed \(R\) the sum of \(F^R\) over frequencies is at most
\[
 (b_0^2-1)
 \left(\sum_{z\in\mathbf Z} e^{-R\pi^2 z^2/(b_0+1)^4}\right)^{L-2}
 \ll_d t^{1/4},
\]
since the inner sum tends to one. Apply Hölder to \(R\) consecutive
independent chunks and divide by \(t^2\) by orthogonality. This
bounds collision of \(p,q\) by \(O_d(t^{-7/4})\).
The map \((p,q)\mapsto(-AB(p+2^{-d}q),p)\) has fibers of size
at most \(AB\), so Cauchy–Schwarz gives the claimed estimate
for \(t>T\), for some fixed \(T\ge5\).

Summing \(|K_{x,x+a}|^2\) over \(x\) kills unequal \(c\)'s
by orthogonality. Thus the squared Frobenius norm is at most
\(t\Pr((a,c)=(a',c'))\). Each such block contracts by \(t^{-1/4}\).
Use 24 blocks. For a specified dyadic total, the initial vector
after the first end block has norm at most
\((1+\epsilon)2^{-e/2}\), by summing absolute masses at each
dyadic coordinate. The terminal vector before the last has norm
at most \((1+\epsilon)\sqrt t\,2^{-e/2}\) by the entrywise bound.
Thus all these odd characters together, after imposing the dyadic
condition, contribute at most
\[
           (1+\epsilon)^2\,2^{-e}\sum_{t>T}t^{-9/2}.
\]
This is less than \(2^{-e}/8\) for \(\epsilon=1/16\).

### Bounded odd orders without a coprimality condition

For each \(1<t\le T\) odd, add dedicated independent blocks of fair
bits. It suffices to bound the unconditioned character average at
each combined frequency of odd order \(t\) and dyadic conductor
\(2^s\) by \(2^{-e}/(8T^2)\). The dyadic indicator averages the
\(2^e\) characters with normalization \(2^{-e}\). There are fewer
than \(T^2\) odd frequencies here.

When \(s\ge2\) take the schedule of pairs above. Group the lower
starts by residue modulo \(\operatorname{ord}_t(2)\) and take
groups of \(t\) consecutive starts **within a single residue
class chosen to have the most pairs**, discarding leftovers.
A group has all its lower bits equal with probability \(2^{1-t}\).
Condition on these events, fixing the lower bits in unsuccessful
groups and all upper bits except the partner of the last start of
each successful group. The common lower bit of a successful group
is fair. Its mixed interaction with its retained column and all
later retained columns vanishes modulo \(t\), since all relevant
slots are separated by at least \(d+1\), and their \(t\) summands
in (6) agree modulo \(t\). At conductor \(2^s\) the diagonal still
has phase \(-1\) from just the last start. The later columns have
trivial dyadic phase. The same orthogonality bound therefore
applies. Averaging over successes costs a factor
\(1-2^{1-t}(1-2^{-1/2})<1\) per group. A sufficiently large
constant \(C=C(d,T)\) gives the required exponential estimate.

For \(s=0,1\), use repeated groups of four slots, at offsets
\(0,D',D'+d,2D'+d\), with \(D'>2d+2\) a multiple of
\(\operatorname{ord}_t(2)\). Separate groups by at least \(d+1\)
between starts. With probability \(1/4\) the first two bits
are complementary and the last two bits are complementary.
Condition on success or failure in each group, fixing failures.
On success there are two independent fair settings. Each pair
change preserves both odd moments, and all mixed terms vanish
modulo two by (5). Thus there are no character interactions
between successful groups. Within one successful group the
exponential part in (6) cancels across the two pairs modulo \(t\),
since one pair is wholly before the other. The single contact at
distance \(d\) gives mixed coefficient \(1\) up to sign. The
normalized character matrix on two bits therefore has norm
strictly below one, uniformly over the finitely many primitive
odd frequencies here. Indeed its unnormalized entries have
modulus one and nonzero determinant, so the largest singular
value is strictly below the Frobenius norm two. Unary phases
do not affect this. Averaging over successes and using a
sufficiently large multiple of \(e+1\) groups proves the bound.

All these schedules can be placed in the same two limbs by
using successive disjoint blocks. Their total lengths and gaps
are \(O_{A,B}(\log(2M))\), since \(T\) is fixed. The trivial
odd character contributes at least \((1-\epsilon)2^{-e}\)
under the dyadic condition by the end blocks. The other characters
cost less than \(2^{-e}/4\) in total. Odd Fourier inversion proves
positivity for every requested residue. This proves the lemma.

## Completing the construction

For a chosen row of the table let \(K\) be its lower correction.
Prescribe \(6Z=R-3-K\bmod M\), solvable by the compatibility
assumption. All placements fit in \(r\) sites by taking \(\delta\)
small enough for the finite menu of masks. The real estimate
and exact successor identity now apply together. For strict
brackets use targets shifted by a sufficiently large constant
times \(X^{2/5}\), decreasing \(\delta\) once so the width
condition remains valid. This proves the theorem.

In particular there is no loss of a factor \(M\) in the real
distance bound when increasing the precision in this construction.
The actual quotient at zero still requires a further argument.
The two endpoint edits use one triangle at a time. Replacing the
parent recursively without maintaining its binary word would
invalidate the correction formula.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_flexible_triangle_endpoints.py)
verifies all four rows with four middle words by directed path
recursion, the product-interval overlaps, 399 exact mixed coefficients
including touching slots, grouped character diagonals and the
lattice estimate on scaled-down examples. The large-order contraction
and uniform threshold follow from the proof.

    python3 -B 04-computation/experiments/chan_pak_flexible_triangle_endpoints.py
    python3 -OB 04-computation/experiments/chan_pak_flexible_triangle_endpoints.py
