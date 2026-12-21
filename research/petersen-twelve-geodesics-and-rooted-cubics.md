# One rooted cubic distinguishes the twelve tournaments along a Gaussian family

**PROVED with finite-exact coefficients.** For every integer \(t\ge0\)
take the Gaussian chart
\[
 a=11+10t,\quad b=2,\quad N=a^2+4,\quad k=(N-a)/2,\quad
 p=6+5t,\quad q=4+5t .
\]
Its directed diameter paths fall into \(a+1\) types. In particular at
\(t=0\) their count and length are both twelve. Put a tournament on
the five residue names and read its signs along the paths. For fixed
\(t\), **one integer**, the maximum over five roots of the sum of
their cubic moments over path types, determines the isomorphism class
of the tournament. No spoke weights are needed.

One can also keep the five rooted values for just **one** path type.
This works for *every* type at *every* parameter with exactly the
following exceptions:
\[
 a=61,\quad N=3725,\quad (x,y)=(29,31),\quad
 j=1,6,11,16,21,26 .
\]
Each of these identifies exactly one pair of distinct classes. Their
common spectrum is \((-113,0,0,0,113)\). This is a collision of the
statistic, not of the labeled paths.

## The two twelves and the retained root

Use the [Gaussian path theorem](tournament-five-petersen-double-cover.md)
and [Lee radius formula](shannon-125-self-dual-petersen-lee-diameter-12.md).
The lattice basis is \((a,2),(-2,a)\). A far corner costs \(a-1\)
horizontal steps, and a return to the same shore needs two spokes.
Up to graph symmetry the directed geodesics are
\[
 W(p,-q,j),\ 0\le j\le p,\qquad W(q,p,j),\ 0\le j\le q .
\]
Here \(W(x,y,j)\) starts at outer zero, goes \(j\) outer steps,
crosses, goes \(y\) signed inner steps, crosses back and takes
\(x-j\) outer steps. The quarter turn multiplies indices by \(k\)
and swaps shores. The two ways to split the outer run give
\((p+1)+(q+1)=a+1\). At 125 these are seven and five.

On the tournament side the number of orbits on the \(2^{10}\)
orientations is
\[
                  (1024+20\cdot16+24\cdot4)/120=12.
\]
An even-order automorphism would yield an involution reversing a pair.
A three-cycle leaves four edge orbits, a five-cycle two. These two
counts of twelve have different sources. Here is an observation connecting
them that survives when the path count grows.

Give the tournament its actual skew signs \(v_{ij}=1\) if \(i\) beats
\(j\) and \(-1\) otherwise. Since \(k\equiv2\bmod5\), collapsing
spokes modulo five gives the ten distinct comparisons of \(K_5\) in
two complementary pentagons. For a bijection \(\pi\) from residues to
names write \(R_W(\pi)\) for the sum of \(v_{\pi(i),\pi(j)}\) along
the projected horizontal steps \(i\to j\), with repetitions. The
graph metric is undirected. Define
\[
 M_W(c)=\frac1{48}\sum_{\pi(0)=c}R_W(\pi)^3,\qquad
             L_t(T)=\max_c\sum_W M_W(c).
\]
There are 24 summands at each root. They are the
[six affine markings of the exceptional \(K_6\)](tournament-five-petersen-circulation.md)
with four choices of unit once the origin is pinned. These are exactly
the powers of the projected Gaussian quarter turn. The five entries
are covariant under relabeling. Sorting them, or maximizing **after**
the sum over paths, gives an invariant. Computing it uses many readings,
unlike a [single path query](tournament-five-petersen-diameter.md).

The linear term has a useful interpretation. The endpoint is nonzero
modulo five on both lists. Edges away from 0 average to zero by
interchanging endpoints. The net flow out of 0 is one. Thus
\(\sum_{\pi(0)=c}R_W(\pi)=12(d_c-2)\), where \(d_c\) is outdegree.
Since \(R=2z\) is even, \(R^3-4R=8(z^3-z)\) is divisible by 48.
This proves integrality. The first moments give only the score sequence,
and any even moment misses distinct converse classes. Forgetting roots
before pooling cubics gives zero, since reversing travel negates the
response and permutes path types after renaming. Retaining the root
until the maximum is essential for this formula. This is a nonlinear
alternative to the [spoke-weighted linear basis](tournament-five-gaussian-diameter-pairing.md).

## The all-parameter reduction

Keep the twelve representatives at \(t=0\). In each list the signed
form depends on \(j\) only modulo five, because transferring a full
outer lap changes no edge count. For a fixed representative write
\(R_W(t)=r+t\ell\). Here \(r\) is the original read and
\[
 \ell=\sum_{i\bmod5}
  \left(v_{\pi(i),\pi(i+1)}\ \pm v_{\pi(i),\pi(i+2)}\right),
\]
with minus on the first list and plus on the second. Increasing \(t\)
adds one full lap on each shore. Precomposing \(\pi\) by negation
preserves its root and negates \(\ell\), cancelling the cubic coefficient.
Both \(r,\ell\) are even, so
\[
            2M_W(c)=\frac1{24}\sum_{\pi(0)=c}
                     (r^3+3tr^2\ell+3t^2r\ell^2)
                    \ \in\mathbf Z[t].
\]
For the constant use integrality at zero. For the two other terms use
divisibility by \(3\cdot2^3\). Thus each rooted entry varies at most
quadratically, even though the statistic is cubic.

**One split.** In the base table all twelve spectra per split are
different and the largest absolute entry is 55. If two multisets
agree at \(t>0\), pair equal entries there. At least one paired
difference of doubled entries has nonzero constant term, or the two
base multisets already agree. Hence \(t\) divides an integer of
absolute value at most \(4\cdot55=220\). Checking through 220 is
exhaustive. Only the second list, residue one, masks 5 and 40 at
\(t=5\) survives. This includes all six stated positions. The two
masks have different score sequences, \(02224\) and \(12223\).
Each spectrum has three zeros and an opposite pair, with signed doubled
amplitudes respectively
\[
       16+12t+6t^2,\qquad 14-3t-9t^2 .
\]
Their difference is positive on \(t\ge0\). Their sum is
\(3(5-t)(t+2)\), explaining both the unique collision and the sign
reversal at 61.

**Pooling.** Each original type occurs once, and each list gains
\(t\) copies of residues 0 through 4. Thus each root sum is cubic
or lower. Here is the whole decoder. Masks are least representatives
with bit zero first on \(01,02,03,04,12,13,14,23,24,34\), and one
means the smaller name wins. The last four columns are the coefficients
of \(L_t\) for \(t\ge1\).

| Mask | \(L_0\) | 1 | \(t\) | \(t^2\) | \(t^3\) |
|---:|---:|---:|---:|---:|---:|
|0|77|77|173|150|50|
|11|89|89|213|181|55|
|5|123|123|293|264|90|
|9|109|109|269|237|75|
|2|159|159|365|300|90|
|4|205|205|485|414|130|
|8|111|92|232|217|75|
|10|158|158|402|361|115|
|12|131|131|299|245|75|
|40|132|132|370|375|135|
|41|178|178|458|417|135|
|76|0|0|0|0|0|

To certify the maximum, for each class subtract every root polynomial
from the displayed winner and substitute \(t=1+u\). All coefficients
are nonnegative. Only mask 8 changes the winning value on extrapolation
to zero. Each pair of displayed cubics has distinct constant terms.
Any positive integer tie divides their difference, and the finite
check finds none. This proves injectivity at every fixed parameter.
At \(t=5\) the two colliding masks now give 19,438 and 28,232.

## An exact 31 versus 32 boundary at 125

Reduce the five individual \(M_W\)'s modulo \(m\) before sorting.
Demand that **every** single path type separately distinguish all
twelve classes. The complete bad set for \(m\ge2\) is
\[
           [2,31]\ \cup\ \{33,36,39,41,44,45,55,69\}.
\]
The upper search limit is 110 by the same 55 bound. Thus 32 is the
least common working modulus, with failures again above it.
For \(W(6,-4,1)\), masks 10 and 41 give
\(\{0,\pm3,\pm17\}\) and \(\{0,\pm3,\pm14\}\), colliding at 31.
At 33 the first split \(W(6,-4,0)\) identifies masks 5 and 40 by
\(14+19=33\). This separates the same adjacent integers as the
[third ladder pair](gilbreath-chan-pak-consecutive-ladder.md) through
a specific signed collision test. It gives no prime-gap implication.

## The twelve overlaps and the twelve holes

Return to the [61-site slab](slab-61-registry-and-two-cap-actions.md).
The overlap addresses are \(z p_i\) on three axes, where
\(z\in\{1,2,-1,-2\}\) and \(p_i\) is the projected unit vector.
For residues \(0,1,2,3,4\) modulo five write
\([z]=0,1,57,-57,-1\) respectively modulo 125. These representatives
are multiplicative since \(57^2=-1\bmod125\). The farthest four
differences from outer zero are
\[
     -29[z]=[z]+5[-z]+25[-z]\quad (z\ne0).
\]
Indeed these are \(\pm28,\pm29\). Among the twelve addresses with
digits \(([z],[m(z)],[m(z)])\) for
\(J(z)=-z,R(z)=-2/z,S(z)=2/z\), only \(J\) reaches diameter.
For \(z=\pm1\) the respective distances are \(12,10,11\), and for
\(z=\pm2\) they are \(12,11,10\), by the Lee formula.
Multiplication by 57 fixes matching \(J\) and permutes \(R,S\)
by conjugation on digits. On each axis, identifying \(-29[z]\)
with \(zp_i\) carries it to
\(B_i^+\to A_i^+\to B_i^-\to A_i^-\to B_i^+\).
This changes radius. Its square is the actual central inversion.
The first power is an address operation.

The holes have a different interpretation. Fix two ordered names
\(u,v\) besides the three axes. For \(i,j,k\) all distinct send
\[
  H_{ij}^+\ \longmapsto\ (u,v,i,k,j,u),\qquad
  H_{ij}^-\ \longmapsto\ \text{the complementary pentagon}.
\]
There are six undirected pentagons containing \(uv\), read uniquely
starting with \(u,v\), and their complements omit it. A complementary
pair is exactly an affine marking, since in a cyclic labeling the
second pentagon uses step two. Thus the sign quotient of the holes
is the six vertices of the marking \(K_6\). This is equivariant for
axis permutations and sign change acting by **complement**.
A Gaussian choice of unit exchanges the two shores within a marking.
There is no single full symmetry identification here. The hole action
of \(S_3\times C_2\) is free, whereas each overlap has a stabilizing
transposition. In particular a repair of all twelve defects must
break some symmetry.

## Reproduction

The [checker](../04-computation/experiments/petersen_twelve_rooted_cubics.py)
covers the 1,024 labeled inputs by disjoint orbits of the twelve masks,
uses all 120 assignments per representative, and constructs the integer
coefficients, exceptions, degree bounds and decoder above. It also checks
the digit distances and the two sheets over the markings.

    python3 -B 04-computation/experiments/petersen_twelve_rooted_cubics.py
    python3 -OB 04-computation/experiments/petersen_twelve_rooted_cubics.py
