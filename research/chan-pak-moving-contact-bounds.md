# A moving contact on a two-apex spine loses more than the fourth letter

**PROVED.** Give each site of a transitive spine two arbitrary win
bits \(u_i,v_i\) for apices \(a,b\). Either orientation of the apex
edge is allowed. Flip one contact at any marked site, say the
\(u\)-bit at site 0. For every prescribed signed gain \(d\), the
number of input words of width \(n\) giving that exact gain is
\[
                       O(2^{1.583 n}).
\]
The constant is uniform in the position, orientation and integer
\(d\). In particular this is strictly smaller than the ternary
height scale. The same bound holds with additional fixed transitive
sites at either end, with arbitrary fixed contacts there, counting
only the free sites in \(n\). On any family with both heights
\(\gg 3^n\), as for two initial 3s and two terminal 0s, even
allowing all possible marks costs only a polynomial factor. Almost
all lower heights and almost all primes are then missed at gain two.

The [single exterior contact argument](chan-pak-one-contact-four-letter-bound.md)
gives a saving of one bit per two sites on the longer side alone.
Here additional savings come from reading **both** central rows
through a ternary sum and a binary difference. We allow the marked
bit to go from zero to one, changing the sign of the target otherwise.

## Two flanking contacts

Hold \(v\) fixed. As in the exterior argument the gain is affine,
with coefficient \(-K_j\) on \(u_j\). This counts paths where site
\(j\) and site 0 flank \(a\), in either order and with just those
two comparisons ignored. Let \(t\ge3\) with the free sites
\(-t,\ldots,t\) surrounding the mark. Let \(Y\) read the \(v\)-row
strictly left of this interval in binary and \(Z\) the reverse
complement of the \(v\)-row strictly to the right, retaining all
places. For \(2\le h<t\),
\[
 K_{\pm h}
 = 2^{2t-h+1}(3^{h-1}+1)YZ+
 B_{\pm h}Y+C_{\pm h}Z+D_{\pm h}+2^{h-1}J.                 \tag{1}
\]
Here \(B,C,D\) depend only on the central \(v\)-bits and at most
the bordering bit on each side. They are \(O(6^t)\), and \(J\)
is independent of \(h\) and bounded by \(Y+Z\).

To verify this, put \(i<j\) for the flanking sites, \(j-i=h\).
Split sites into the three gaps before, between and after the apices,
traversed in increasing order. For either apex order, sites before
\(i\) have two choices, the gap immediately after \(a\) forbidden.
Sites after \(j\) have two choices, the gap before \(a\) forbidden.
The \(h-1\) internal sites have three choices in order \(j,a,i\)
and only the gap not incident to \(a\) in order \(i,a,j\).

When the first site after \(b\) is in the left exterior and the last
before \(b\) in the right exterior, those exterior choices contribute
\(Y,Z\) respectively. The central choices give the displayed leading
coefficient. If the first test is outside left and the last inside,
the weight on the left is \(Y\) and all right exterior sites are
forced. The opposite case gives \(Z\). If neither exterior supplies
its corresponding test both are forced. These central counts per
apex order and flanking order are each bounded by
\(2^{2t-h}3^{h-1}\le6^t\).

There are also cases with **both** endpoint tests decided on the
same side. When \(b\) is first, the gap after \(b\) may start in
the left exterior and the gap before it have no sites further right,
possibly being empty. The two-way splits of that exterior satisfying
these tests count at most \(Y\). Every central site before \(i\)
must go in the middle gap, those after \(j\) in the final gap,
and only \(j,a,i\) is possible. Its interior has \(2^{h-1}\)
assignments. Reflecting gives the right contribution bounded by
\(2^{h-1} Z\). These two terms give \(J\). When all sites of a
nonempty exterior occupy one gap, a remaining test there can read
only its bordering bit. This proves (1).

## The binary difference

Write \(r_k=1-v_k\). In the ring modulo \(2^t\) define
\[
 L=\sum_{k=1}^{t-1}2^k(r_k+3^{-k}r_{-k}),\qquad
 T=r_{-1}+r_0+\sum_{k=1}^{t-1}2^kr_k .
\]
Then
\[
 B_h-B_{-h}\equiv -2^{t-h}(3^{h-1}L+T)\pmod{2^t}.          \tag{2}
\]
The corresponding \(C\) difference is the negative of this
expression after replacing \(r_k\) by \(1-r_{-k}\), by reversing
all arcs and the site order.

Here is a direct derivation. \(B\) counts central choices when the
first site after \(b\) is in the left exterior and its preceding
gap ends at central site \(k\), with multiplier \(r_k\).
The following entries sum over both apex orders. The two columns
give the two flanking orders, and unspecified entries are zero.

| \(k\) | \(j,a,i\) | \(i,a,j\) |
|---|---:|---:|
| \(k<i\) | \(2^{t+k}2^{h-1}\) | 0 |
| \(k=i\) | \(2^{t+i}2^{h-1}\) | 0 |
| \(i<k<j\) | \(2^{t+i}2\cdot3^{k-i-1}2^{j-k-1}\) | \(2^{t+i}[k=j-1]\) |
| \(k=j\) | 0 | \(2^{t+i}\) |
| \(k>j\) | \(2^{t+i}2\cdot3^{h-1}2^{k-j-1}\) | \(2^{t+i}2\cdot2^{k-j-1}\) |

For instance at an internal \(k\), the descending order frees
three choices before \(k\) and two after it among the internal sites.
In the ascending order all these sites lie in one gap. If \(b\)
is first the last of them ends its preceding gap, and if \(b\) is
last that gap can end at \(j\). At \(k<i\) only the order with
\(b\) first is possible, and at \(k=i\) only the other. Subtract
the rows evaluated at \((0,h)\) and \((-h,0)\). Sites outside
\([-h,h]\) cancel, and the rest reduce to (2).

## Separating trits and signs

Take \(m\) free sites on the left and \(l\) on the right.
For the moment suppose the first left free bit of \(v\) is a win
and the last right free bit a loss. Put
\[
 N=\min(m,l),\qquad M=\max(m,l),\qquad t=\lfloor0.38 N\rfloor .
\]
Then \(Y,Z\ge 2^{N-t-1}\). We assume \(N\) sufficiently large.
Freeze all \(u\)-bits except at \(\pm h,\ 2\le h<t\). For any
prescribed gain, (1) determines the integer
\[
       \sum_{2\le h<t} s_h\,2^{t-h}(3^{h-1}+1),
       \qquad s_h=u_h+u_{-h}\in\{0,1,2\}.                   \tag{3}
\]
Indeed the errors summed over all central sites are
\(O(t6^t(Y+Z+1))=o(2^t YZ)\) since \(0.38\log_2 6<1\).
Two different integers in (3) cannot give the same gain.

For \(j=\lceil t/\log_2 6\rceil+2\), specify the trits through
\(j\) freely. In the tail of (3) the powers-of-three part is
divisible by \(3^j\), and the remaining part is nonnegative and
below \(2^{t-j+1}<3^j\). Hence both parts are known separately.
Reading the former modulo three after division by \(3^j\) gives
the first unknown trit, and successively all the rest. Thus (3)
allows at most \(O(2^{\lambda t})\) trit patterns where
\(\lambda=\log_2(3)/\log_2(6)\).

For fixed trits, two assignments differ by a vector of signs
\(e_h\in\{-1,0,1\}\) on the positive sites and their negatives on
the negative sites. The common terms in (1), including \(J\), drop
out. A collision requires
\[
    \sum_h e_h\big((B_h-B_{-h})Y+(C_h-C_{-h})Z+
                                  D_h-D_{-h}\big)=0.         \tag{4}
\]
Over the free \(v\)-bits, the expected number of nonzero sign
vectors satisfying (4) is bounded by an absolute constant.
Indeed whenever either linear coefficient is nonzero, fixing the
other address determines the first, costing probability
\(O(2^{-N+t})\) even after conditioning the central and bordering
bits. Summing over \(3^t\) signs is harmless.

If both coefficients vanish, let \(j\) be the largest nonzero
index of \(e\). By (2), dividing by \(2^{t-j}\), we obtain
\[
  L+\theta T=0\bmod 2^j,\qquad
  \theta=\frac{\sum e_h2^{j-h}}{\sum e_h2^{j-h}3^{h-1}},
\]
and the reflected equation with the same \(\theta\). The numerator
and denominator are odd. After fixing \(r_{-1},r_0,r_1\), these
two equations successively determine both bits at each radius
\(k=2,\ldots,j-1\). At binary digit \(k\), after subtracting the
known lower contributions, their coefficient matrix modulo two is
\[
 \begin{pmatrix}1+\theta&3^{-k}\\-3^{-k}&-1-\theta\end{pmatrix}
 \equiv\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
Thus the probability is at most \(4^{-(j-2)}\), summable even with
\(O(3^j)\) possible signs. The number of assignments with a fixed
trit pattern and prescribed gain is bounded by one plus the number
of nonzero sign vectors, by comparing to any one solution. The
same bound works **simultaneously** for every trit pattern and
every choice of the other \(u\)-bits.

## Adding the outer sites

On the longer side, also allow \(u\)-bits at every other distance
from \(t+20\) through \(M-20\). For a right site at distance \(h\)
in this range the main term of its coefficient is
\[
              2\cdot3^{h-1}2^{-h}\cdot 2^{2t}YZ
\]
up to fixed multiplicative constants from the \(t\) inner bits
at either end of the addresses. More precisely set \(Y_0\) to
the binary value of the full \(v\)-row strictly left of 0 and
\(Z_0\) to the reverse-complement value strictly right of 0.
The exact normalization is
\(G_h=2\cdot3^{h-1}2^{-h}Y_0 Z_0\).
We have \(K_h/G_h\in[0.95,1.05]\). To see this, count directly as follows. Let \(Z_h=\lfloor Z_0/2^h\rfloor\).
The two exterior tests give
\(2(3^{h-1}+1)Y_0 Z_h\). For all other terms at most one
exterior supplies a test and the split there has at most \(Y_0\)
or \(Z_h\) possible choices. Each leaves at most \(3^{h-1}\)
internal assignments. Hence the absolute remainder is at most
\(4\cdot 3^{h-1}(Y_0+Z_h+1)\). The two exterior readings are at
least \(2^{19}\) in the stated range. This gives the estimate.
For a longer left side reflect the calculation.

The selected outer coefficients are superincreasing since the
nominal ratio is \(9/4\) and \(1.05/(9/4-1)<0.95\).
The variation from all central bits is below \(0.1G_{t+20}\)
by (1), its negligible summed error and the geometric series
with ratio \(3/2\). Comparing two solutions at their largest
differing outer distance therefore forces **all** selected outer
bits equal. This step precedes the trit argument, so the choice
of their values may depend on \(v\) without any conditioning cost.

The total saving in binary digits, up to bounded rounding, is
\[
 (M-t)/2+(2-\lambda)t
 \ge M/2+0.38(1.5-\lambda)N-O(1)
 \ge 0.417(M+N)-O(1).
\]
For bounded \(N\) the exterior argument alone on the longer side
suffices. Finally dispense with the two \(v\)-bit assumptions.
If the first left win is delayed by \(a\) initial zeros and the
last right loss by \(b\) terminal ones, absorb those sites in
the fixed outside arms and use the result on the remaining free
positions. The discarded \(v\)-bits are forced and their \(u\)-bits
cost at most \(2^{a+b}\) choices. This includes a missing win or
loss by discarding the entire respective side. The sum has a
convergent geometric factor \(2^{-0.583(a+b)}\), proving the claim.

## Reduction at small heights

**PROVED.** A more general obstruction follows even without the
fixed growth hypothesis. Remove all common initial zeros and common
terminal threes, which are universal sources and sinks preserving
both counts. On the resulting word of \(n\) sites let \(p+1\)
be the shortest initial segment supplying distinct sites beaten
by the two apices. Use the union of the available wins on the two
boards, and put \(p=n\) if impossible. Define \(q\) from terminal
segments and apex losses in the same way. Let \(w=n-p-q\).
Among pairs with both heights at most \(X\) and \(w\ge2\), the
number of inputs for fixed \(n,p,q\), mark and gain is
\[
 \ll 2^{p+q}2^{1.583w}
 \ll X\,2^{-(\log_2 3-1.583)w}.                              \tag{5}
\]
Indeed a prefix of length \(p\) without two such sites either
has just one site with both wins and no other wins, or has one
row entirely zero. In the first case the exceptional site could
have any position, still \(O(2^p)\) choices. The suffix has the
analogous bound. Fix these two ends. The theorem above applies
when the mark is in the middle. Otherwise the exterior-contact
theorem applies to the whole middle.

For the second inequality, use the first position admitting a win
and position \(p+1\) as the two distinct sites, assigning the two
apices accordingly. This works by minimality since
the first site offers a win and the last site a loss. Use the last
site and site \(n-q\) for the corresponding two losses. The two
segments are disjoint, and only one can contain the mark, so the
selected tests hold simultaneously on one board. For a fixed
apex order begin the two gaps after the apices at the selected
win sites. End the two gaps before them at the selected loss sites.
Each other position between the two initial sites has two choices,
as does each position between the two final sites. The \(w-2\)
interior sites have three. This gives at least
\(2^{p+q-2}3^{w-2}\) paths, proving (5).

Thus \(n=O(\log X)\) whenever \(w\ge2\). Even summing over
lengths, delays and marks, the case
\(w\ge 4000\log_2\log_2 X\) contributes \(o(X/\log X)\)
possible heights as \(X\) grows. Any positive-density coverage
must rely on words with only a very short middle or overlapping
delays. In particular (5) does not eliminate long prefixes in
which only one row varies, such as those over \(0,2\) preceding
the contact edit \(1030\to1130\). Whether all low-height regimes
together can attain positive density remains **OPEN**.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_moving_contact_bounds.py)
compares (1) and the table against a three-gap path recursion using
deterministic sample rows through radius 20. It verifies (2) on
every central row through radius six, the outer domination on
sample arms of lengths 120, 140 and 200, and the small-height
example for every indicated prefix through length five.

    python3 -B 04-computation/experiments/chan_pak_moving_contact_bounds.py
