# Signed second rows separate competing Gilbreath reconstructions

**PROVED.** On a common ordered bin list, a positive rescaling of the
signed second row on one support of the larger candidate depth
identifies both the entrance depth and the entire orientation, with a short exception at depth two.
This is a local restriction on a proposed competitor for the
[height-six branch](gilbreath-six-collatz.md). It holds before any
primality test. It also quantifies how many signed entries a different
reconstruction must change.

Let \(\nabla x_i=x_{i+1}-x_i\), \(Dx=|\nabla x|\). On \(m\) vertices
write
\[
 p_i=6k_i-1+2z_i,\qquad g=\nabla p/2,\qquad x=\nabla g.
\]
Use the same bins \(k_i\) with bits \(z'_i\) for a second word, and
require both label lists to increase strictly. Take two distinct pairs
\((u,z),(v,z')\), where \(2\le u,v<m\), satisfying throughout their lists
\[
 D^{u-1}g\equiv1\pmod3,\qquad D^{v-1}g'\equiv1\pmod3.
\]
No marked core, cutoff or wall is assumed. Let \(U=\max(u,v)\),
\(L=\max(4,U)\). For every real \(\lambda>0\), put
\(E_\lambda=\#\{i:x'_i\ne\lambda x_i\}\).

* For \(U\ge3\), every \(U-1\) consecutive entries of \(x\) contain a
  discrepancy. For \(U=2\), every three entries do. Thus
  \(E_\lambda\ge\lfloor(m-2)/\max(3,U-1)\rfloor\). When \(u\ne v\)
  the first assertion does not even require common bins.
* At unit scale the additional count
  \[
                       E_1\ge \left\lceil 2m/L\right\rceil-2
  \]
  holds. At \(U=2\) one also has
  \(E_1\ge\lfloor(m-2)/2\rfloor\) and
  \(E_\lambda\ge\lfloor(m-3)/2\rfloor\) for arbitrary positive scale.
  The asymptotic unit-scale coefficient \(2/L\) is sharp at depths 2,
  3 and every power of two.

## One support detects a second reconstruction

On a run of matches, include both additional vertices needed to compute
the signed entries. Then \(D^r g'=\lambda D^r g\) on that support for
every positive row fitting there. Suppose it has at least \(U+1\)
vertices. By symmetry take \(u\le v\). One entry of row \(u-1\) shows
that \(\lambda\) is rational with denominator prime to 3 because the
source entry is 1 modulo 3. If \(v>u\), the source row \(v-1\) is
zero modulo 3, while the target row is 1 modulo 3. This is impossible.

Thus \(u=v\) and \(\lambda\equiv1\pmod3\). Write
\[
 e_i=z'_i-z_i\in\{-1,0,1\},\qquad
 \nabla^2 e=(\lambda-1)x .
\]
Consequently \(e\) is affine modulo 3 on the support. For \(\lambda=1\)
it is affine over the integers, hence constant on four or more
vertices. A constant \(e=\pm1\) makes \(z\) constant and all the gaps
multiples of 3, contrary to the strip. A constant zero gives global
equality by the [two-sided decoder](gilbreath-six-collatz.md).
For clarity, after \(u\) matching bits, changing the next bit by one
changes the exposed gap by one. The other inputs are fixed, so the
apex passes through integer folds \(t\mapsto|t-c|\), each preserving
adjacency. Two adjacent apex values cannot both be 1 modulo 3.
Propagation in either direction gives equality.

Suppose now \(\lambda\ne1\). Constant \(e\) forces \(x=0\) throughout
the support, contradicting the positive row. Otherwise each three
consecutive values of \(e\) are a permutation of \(-1,0,1\).
An interior zero has opposite neighbors, making \(\nabla^2e=0\)
there over the integers. Hence the corresponding \(x\) is zero,
forcing
\[
             2z_i\equiv z_{i-1}+z_{i+1}=1\pmod3
\]
because the neighboring orientation errors have opposite signs.
No bit satisfies this. Five vertices always contain an interior zero.
With four vertices only \((0,1,-1,0)\) and its negative escape.
They give opposite signed second entries, hence gaps \((A,B,A)\)
and \(D^2g=0\), impossible for \(u=3\). This proves the run bounds.
For \(u=2\), four vertices really can match at nonunit scale. The
two words with gaps \((3,7,3)\), \((4,5,4)\) and bits \(0011,0101\)
on common bins satisfy both strips and have \(x'=x/4\).

## Counting unit-scale errors

Partition the \(m-1\) integer slopes \(\nabla e\) into maximal constant
runs. There are \(E_1+1\) runs. A nonzero slope lasts at most two steps.
A zero slope lasts at most \(U-1\) steps. Indeed a nonzero constant
\(e\) on \(U+1\) vertices violates the strips. A constant zero there
would force equality for equal depths or violate
[depth separation](gilbreath-orientation-overlap.md) for different ones.

If a zero slope lasts \(L-1\) steps, it covers \(L=U\) vertices.
When \(e=0\) there, any adjacent nonzero slope lasts only one step
because two equal nonzero steps from zero would leave the range.
When \(e=\pm1\), both bit words are constant there. Each must change
at any available neighboring vertex to avoid a monochromatic run
of \(U+1\) vertices. Thus the neighboring slope has magnitude two
and again lasts only one step. This argument applies at either end
whenever the neighbor exists.

It follows that each two adjacent runs together last at most \(L\)
steps. Pair the runs, allowing a last unpaired run of length at most
\(L-1\). Thus \(m-1\le (E_1+2)L/2-1\), as claimed.

## The short depth

For \(u=v=2\) the argument with four vertices excludes two successive
unit-scale matches. For nonunit scale exchange words so \(0<\lambda<1\).
At a matched entry the two nonzero signed integers have the same
sign and absolute values 1 modulo 3. Their difference is bounded by
4 in magnitude, so has magnitude 3. Therefore the matched center
of \(e\) is \(1\) or \(-1\), with one zero neighbor and one opposite
neighbor.

If the center is \(1\), the signed source entry is positive and
\(z_i=0\). Since \(x_{i-1}\equiv z_{i-1}-2z_i+z_{i+1}\equiv1\),
the zero neighbor has bit 0 too. The analogous bit is 1 for center
\(-1\), by the same calculation with signs reversed.

Two matched centers two steps apart must have the same sign, since
a shared zero would have to carry their common bit and a shared
nonzero must be opposite to both. A shared zero now makes three
source bits equal, forbidden by the strip. A shared nonzero gives
\(e=(1,-1,1)\) or its negative across the three vertices. In the
first case the bits are \(010\) and \(101\). Their signed source
and target entries are respectively positive and negative, by their
residues and the depth-two strips, yet the target minus source is
\(+4\). The negative case reverses all signs. Both are impossible.
Separate even and odd entry indices and pair within each class to
obtain \(E_\lambda\ge\lfloor(m-3)/2\rfloor\).

## Sharpness at recursive scales

Take \(u=v=2^a\ge4\), \(k_i=K+i\) and
\(z_i=\lfloor i/u\rfloor\bmod2\), \(z'_i=1-z_i\).
Every \(u\)-gap window is constant 3 with one perturbation of size
\(\pm1\). Its first absolute difference is binary, and all subsequent
rows are exactly the Rule 90 parity calculation in sheared coordinates.
The apex of the window with perturbation at offset \(j\) is
\(\binom{u-1}{j}\bmod2=1\). Indeed over \(\mathbb F_2\),
\((1+t)^u=1+t^u\), and division by \(1+t\) gives every coefficient
one. Conversely every offset occurs on the periodic word and all
coefficients are odd only at these depths, by the binary factorization
of \((1+t)^{u-1}\).

The signed second rows are negatives of one another. They differ
on two entries per \(u\), with \(u-2\) consecutive matches between
successive pairs. This attains both the run bound and the unit-scale
asymptotic density. Allowing a negative scale would erase every
discrepancy. For depths 2 and 3 take repeating bits \(0011,1001\)
respectively for source and target, and the following repeating
half-gaps.

| Depth | Source | Target |
| --- | --- | --- |
| 2 | 3, 4, 3, 2 | 2, 3, 4, 3 |
| 3 | 9, 7, 6, 8 | 8, 6, 7, 9 |

The common bin increments follow by subtracting the bit increments
and dividing by three. Direct cyclic differencing gives both strips
and two discrepancies every four entries.

**OPEN.** These constructions are integer strip controls. They do
not assert consecutiveness, primality, or the marked 4 and 3.
For a genuine survivor, the [prime rigidity theorem](gilbreath-rough-affine-obstruction.md#rigidity-from-just-the-signed-second-row)
already forbids distinct long prime reconstructions sharing the
signed row up to positive scale. On the same bins even a composite
strip rival would have to change many signed entries. Neither
obstruction supplies a second reconstruction from the first.
The genuine internal cone beginning at 9859 in the
[decoder example](gilbreath-six-collatz.md) already passes the
necessary strip at depth 3. A direct route from the first-failure
wall or from actual prime adjacency to the required competitor
is still missing.

## Two errors on almost every block of a prime strip

**PROVED using the cited short-interval estimate.** Let the source
be the primes above 3 in \((M-H,M]\), where \(M^\tau\le H\le M\)
and \(7/12<\tau<1\) is fixed. Suppose the source passes its strip.
Consider any distinct passing pair on the same bins whose increasing
labels have no prime divisor at most \(Z=Z(M)\to\infty\).
Suppose \(U\to\infty\), \(U=o(m)\). Then for every
\((a,b)\in\mathbb F_3^2\setminus\{(0,0)\}\),
\[
 \#\{i:a x_i+b x'_i\ne0\pmod3\}\ \ge\ (2-o(1))m/U.
\]
The same lower bound holds for \(\#\{i:|x'_i-x_i|=1\}\), giving
unit-scale discrepancies simultaneously modulo every integer
\(q\ge2\), including the Rule 90 parity row.

The relations may even vary from block to block in a common partition
described below. In particular, a rational rescaling, of either sign,
can be cleared to a primitive integer relation and then reduced modulo
three. An irrational scale only matches simultaneous zeros.
The lower bounds concern a **second** passing reconstruction. They
make no assertion that one exists.

### The finite block argument

Call a vertex pinned if its opposite label \(p_i\pm2\) in the same bin
has a prime divisor at most \(Z\). Thus \(z'_i=z_i\) at every pin.
Take a block of \(U+1+2B\) vertices, \(B\ge3\), with a run of three
pins in each of the two end buffers of length \(B\).

On any subinterval where the displayed linear relation holds for all
its internal signed entries, \(a z+b z'\) is affine modulo 3. A triple
of pins forces it to be constant, since the triple takes at most two
values. On a subinterval of at least \(U+1\) vertices containing
that triple this is impossible.

* If \(a+b=0\), the constant is zero and \(z=z'\), contradicting the
  separation of depths or the two-sided decoder.
* If exactly one coefficient vanishes, its counterpart's bits are
  constant. If \(a=b\ne0\), then \(z+z'\) is constant in
  \(\{0,1,2\}\) and the pins exclude 1. Again a bit word is constant.
  Its strip would have a zero modulo three.

Now suppose there is just one error, centered at vertex \(i\).
The subintervals ending and starting at \(i\) each satisfy the
relation. If \(i\) lies in an end buffer, the opposite subinterval
contains the whole core and the other pinned triple, impossible.
Otherwise both sides have constant \(a z+b z'\), and the constants
agree at \(i\), eliminating the error. Thus each relation fails at
least twice per such block.

Between the two pinned triples there must be a differing vertex
by the same decoder and separation argument. At the first such
vertex the two preceding errors \(e\) are zero. At the last such
vertex the two following errors are zero. These give two distinct
entries of \(\nabla^2e=x'-x\) equal to \(\pm1\), even if there is
only one differing vertex.

### Counting pins uniformly

For each fixed \(Q\ge5\), use the fixed modulus
\(W=6\prod_{5\le q\le Q}q\), with products over primes.
The [short-interval progression estimate, equation (1)](gilbreath-growing-depth-local-gcd.md)
gives equidistribution of the source primes in the reduced classes
modulo \(W\). Here are details for the lengths used here. Choose
\(7/12<\rho<\tau\). Discard integers below \(M^{1/2}\), costing
\(o(H/\log M)\). In each remaining dyadic range \([X,2X]\), split the
intersection into intervals of length at most \(X^\rho/2\), using
at most one short remainder per range. For fixed \(W\) the possible
exceptional prime eventually avoids \(W\), as explained in the
[prime packet proof](gilbreath-orientation-prime-packets.md).
The summed error at exponent \(\rho\) is
\(O((H+M^\rho)\exp(-c(\log M)^{1/4}))=o(H/\log M)\).
The common integral is at least of order \(H/\log M\).

Let \(F\) count all unpinned vertices, independently of the rival.
For \(Z\ge Q\) and each source sign, one of the \(q-1\) reduced
classes at each \(q\ge5\) is excluded if the other label survives.
The Chinese remainder theorem gives
\[
 \frac{F}{m}\le\prod_{5\le q\le Q}\left(1-\frac1{q-1}\right)+o_Q(1).
\]
Sending \(Q\) to infinity after \(M\) gives \(F=o(m)\) by divergence
of the reciprocal prime sum. No growing-modulus equidistribution
at the roughness cutoff is needed.

Partition into disjoint blocks of \(U+1+2B\) vertices and discard
the remainder. Each block missing a required triple uses at least
\(\lfloor B/3\rfloor\) unpinned sites. The number of good blocks
is therefore at least
\[
 \left\lfloor\frac{m}{U+1+2B}\right\rfloor
     -\frac{F}{\lfloor B/3\rfloor}.
\]
Choose \(B=\lceil3+\sqrt U+U\sqrt{F/m}\rceil\).
Then \(B=o(U)\) and this lower bound is \((1-o(1))m/U\).
The partition depends only on the source, cutoff and depth bound.
This proves both assertions.

## Finite controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_reconstruction_separation.py)
runs from the repository root.

    python3 -B 04-computation/experiments/gilbreath_reconstruction_separation.py

It takes 3 through 7 vertices, every bin increment in \(\{0,1,2,3\}\),
every binary orientation giving strictly positive gaps, and every
depth from 2 to one below the vertex count. On 5,456 bin tapes there
are 173,490 increasing words and 120,768 passing pairs of depth and
orientation. The tests compare 3,647,683 unordered pairs of passing
reconstructions, including 2,023,299 of different depths. All
positive ratios giving any nonzero match are checked, together
with scale one. Remaining ratios match only simultaneous zeros.
Additional controls include the short exception, the genuine
interior cone, both small periodic words and the single-perturbation
construction at depths 2 through 65, including the nondyadic failures.

The two-buffer test takes \(U=4,\ldots,8\), \(U+7\) vertices,
all bin increments one, and every pair with maximum passing depth
\(U\) sharing the first and last three bits. It verifies the two
unit changes and all eight nonzero coefficient pairs on 504
equal-depth and 1,456 different-depth examples. This tests the
local argument independently of how the equal bits were obtained.
