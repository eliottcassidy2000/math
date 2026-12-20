# Absolute folds preserve independent differences in selected prime cones

**PROVED for a hypothetical late first failure, using the linked
prime-sign results.** Fix \(21/40<\alpha<1\) and positive integers
\(K,D_0\). Suppose the first failure at \(N\) has winning heights
\(6,4,3,2\), entering three at date \(u\). Write
\[
  q_0=3,\ q_1=5,\ldots,\quad g_i=(q_{i+1}-q_i)/2,\quad
  A(t,i)=(D^t g)_i,\quad (Dg)_i=|g_{i+1}-g_i|.
\]
Let \(s<N\) be the last earlier wall one, \(p=N-s\) and
\(m=\lfloor N^\alpha\rfloor\). For all sufficiently large such
\(N\) one can select **the same \(K\) disjoint intervals** of
\(8m\) top gaps each in the terminal cone \([p,N]\), with starts
\(x_1,\ldots,x_K\), so that all the following hold.

1. At every \(0\le t<m\) the \(KD_0\) actual folded words
   \[
    X_{v,d}(t)=\big(A(t,x_v+d+i)\big)_{0\le i<6m},
               \qquad 1\le v\le K,\quad 0\le d<D_0,               \tag{1}
   \]
   together with the all-ones word, are linearly independent
   **both modulo two and over the reals**. This includes all
   the folds through \(u\) by the
   [three-decrease estimate](gilbreath-three-decreases.md#application-to-the-path).
   Even the integer signed rows in the [earlier test](gilbreath-rounded-prime-cones.md)
   have these same binary reductions after using half-gaps.
   Here the independence holds after the actual absolute folds.
2. Any two of the words disagree in every one of these rows, in
   the sense that each row has at least one differing coordinate.
   At \(u-1\) and \(u\) at least one difference per pair is
   an **odd multiple of three**. In fact this holds from \(u-1\)
   through \(m-1\), since the
   [forced strip](gilbreath-six-collatz.md#what-is-forced) is one
   modulo three at \(u-1\), then zero modulo three.
   In each cone a site at row \(m\) is odd. Following its unique
   odd parents gives an actual odd path down to \(u\). This does
   not prescribe the larger-parent path.
3. For a fixed pair let \(Z_t\) count differing **parities** in (1).
   Consider **any** \(H=2^r\) sampled dates \(t\) in \([0,m)\)
   in arithmetic progression with dyadic step, including step one.
   Then
   \[
           \sum_t Z_t\ \ge\ 3^r,\qquad
           \prod_t Z_t\ \ge\ H^{H/2},\qquad
           \sum_t Z_t^{-\lambda}\ \le\ (1+2^{-\lambda})^r
                         \quad(\lambda>0).                     \tag{2}
   \]
   For any fixed \(0<\epsilon<1/2\), all but
   \(O_\epsilon(H^{1-c_\epsilon})\) of these dates have at least
   \(H^{1/2-\epsilon}\) disagreements for some \(c_\epsilon>0\).
   The bounds (2) hold for every nonempty XOR of the words.
   For counts of nonzero integer or real readings they hold
   for any fixed nonzero real linear combination without intercept.
   Thus the total count applies even after rescaling one word.
   The constant word in part 1 separately rules out an exact
   affine fit in any row.

The quantification over dates is simultaneous. In particular (2)
can begin at \(u-1\) and include a power of two comparable to \(m\)
of the following rows. The exceptional set estimate alone would
not suffice at the prescribed date. The rank argument gives an
individual witness there.

## 1. From a lag mismatch to simultaneous independence

A single high row suffices. Set \(R=KD_0^2\) and \(h=(2^R)!\).
The large constant is harmless since \(K,D_0\) are fixed.
Use the [folded-lag theorem](gilbreath-folded-lags.md) at
\(t=m\) with exponent strictly between \(\alpha\) and 1, and
with fixed odd-part bound at least \(h\). It gives \(K+2\)
starts \(j\) with \(A(m,j)\ne A(m,j+h)\) modulo two,
mutually separated by more than \(20m\) for large \(N\).
Discard at most two within \(9m\) of either endpoint of
\([p,N]\). Keep \(K\) and work on this row in binary.

At each such \(j\) the \(R\) words
\[
       \big(A(m,j-R+e+i)\bmod2\big)_{0\le i\le h+R},
                            \qquad 0\le e<R                      \tag{3}
\]
are independent. Indeed a nonzero relation has shift polynomial
\(S^a F(S)\) with \(F(0)=1\) and \(a+\deg F<R\), where \(S\)
advances a site. In the quotient ring by \(F\), \(S\) is a
unit in a ring of at most \(2^R\) elements. Thus \(F\) divides
\(1+S^h\), including the trivial case \(F=1\). Apply the
quotient polynomial at the alignment \(i=R-a\). It uses only
\(0\le i\le R+h\) and forces equality at \(j,j+h\), impossible.

Partition (3) into \(KD_0\) consecutive groups of \(D_0\)
words. Process the \(K\) starts in order, choosing one group
per start to keep all chosen words independent. Indeed the
candidate spans at a start form a direct sum. The previous span
has dimension at most \((K-1)D_0\). At most that many candidate
spans can intersect it nontrivially, since a nonzero vector from
each such intersection would be independent. Hence a group is
available.

If the chosen group begins
at shift \(e_v\), put
\[
                 x_v=j_v-R+e_v-3m .
\]
All the original intervals are disjoint and in range. Any
nonempty XOR of their shifted words has a one at row \(m\)
somewhere in \([3m,3m+h+R]\), by the independence just proved.
This is a common central interval, of fixed length for the whole
argument. In particular every individual cone has such a one.

Modulo two adjacent absolute difference is \(\Delta=1+S\).
Any constant XOR at an earlier row \(t<m\) would vanish at
row \(m\) throughout that central interval by \(\Delta^{m-t}\).
All the relevant inputs are within (1). Thus the words and
the constant are independent in every earlier row. An odd
square minor also proves independence over \(\mathbb R\).

## 2. How much disagreement survives the folds?

Here is a local fact about a binary row and its successive
\(\Delta\) images. Given a one at the last of \(H=2^r\) rows
in column \(i\), count ones in the columns
\[
                   i-(H-1)\ \text{through}\ i+2(H-1)             \tag{4}
\]
on each row. Assume all these columns are available.
The counts obey (2), for a completely arbitrary input.
Cancellations from other ones are allowed.

To see this, color cells by the two parities of time and space.
Each of the four classes evolves on the doubled lattice by the
same rule since \(\Delta^2=1+S^2\).
When \(H\ge2\), among the top two rows find three ones in
**three different classes**. One is the given one. Its two
parents are opposite. If the left parent at \(i\) is one,
inspect the parent at \(i-1\). If that is one use it, otherwise
the final row has another one at \(i-1\). If the right parent
at \(i+1\) is one, use the mirror test with the parent at
\(i+2\). Both time parities occur, one once and one twice.

These are three seeds on the respective last rows of the
decimated arrays of height \(H/2\). Their displacements are
between \(-1\) and \(2\), so all three recursive intervals fit
in (4). The arrays are disjoint as sets of cells. At the
time parity with two children, if their counts at one time
are \(a,b\), the parent count is at least \(a+b\). For the
other time parity it is at least the one child's count.
Summing gives the first bound in (2) by induction from \(H=1\).
Using \(\log(a+b)\ge\log2+(\log a+\log b)/2\) gives mean log
count at least \(r(\log2)/2\). Finally
\[
             (a+b)^{-\lambda}
             \le 2^{-\lambda}(a^{-\lambda}+b^{-\lambda})/2
\]
gives the last bound in (2). For the exceptional set multiply
the latter by \(H^{\lambda(1/2-\epsilon)}\), and choose \(\lambda>0\)
small. The resulting exponent of \(H\) has value one at zero
and derivative \(-\epsilon\) there.

For a nonempty XOR of (1), let \(b\) be the last sampled date
and \(l\) the dyadic stride. The row-\(m\) witness has an odd
ancestor in row \(b\) in columns from \(3m\) through
\(3m+h+R+(m-b)\). Since \(\Delta^l=1+S^l\), take just its
spatial residue modulo \(l\) on the sampled dates. On this
grid (4) fits in (1), since \((H-1)l\le b\) and \(h+R=o(m)\).
Thus all counts in (2) are valid on the claimed finite windows.

For a nonzero real linear combination, stack all the zero sites
on the sampled rows as homogeneous equations on the coefficients.
The matrix is integral. It has a nonzero real null vector, hence
a primitive integer null vector by rational elimination and
division by the gcd. Its reduction modulo two is nonzero. The
ones of this XOR can occur only at nonzero sites of the original
combination, proving the count bounds for real weights too.

## Limits and tests

A lone one at an interior input site and zeros elsewhere realizes
all three bounds in (2) with equality on consecutive rows.
At time \(t\) its weight is \(2^{\operatorname{popcount}(t)}\)
by the binary Pascal formula. The rightmost one remains at its
original site. One specified date may therefore have only one
witness, even with ample room. The margins matter too. An input
with a single one at the left boundary has only one survivor
per row. These controls differ from the
[single toll on a straight path](gilbreath-straight-rail-exact-sierpinski-odd-mass.md),
which gives an upper bound from a specified boundary.

The lag test supplies the sites where histories can be selected.
It does not imply that **every prescribed pair** of disjoint
blocks differs after folding. Even genuine short prime examples
can lose information. The consecutive blocks \(7,11,13\) and
\(17,19,23\) have signed second differences of opposite signs and
the same absolute second difference. The main obstruction remains
that a large independent family of entries one modulo three can
still be one modulo three at every site. A contradiction for the
branch would need an additional restriction on that family.

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_folded_cone_rank.py)
tests the counts, products and negative moments at powers 1, 2
and 3. For heights 1, 2 and 4 it exhausts all \(4H-3\) input
bits feeding (4), retaining respectively 1, 16 and 4,096 cases
with a final one. It adds 2,048 deterministic draws per height
8, 16, 32 and 64 before filtering, plus the isolated and boundary
controls. The local independence test exhausts binary words of
length \(h+2R\) for \((R,h)=(1,1),(2,2),(3,6)\), using smaller
common periods for these degrees.

For a separate actual-prime control, start counting gaps at zero
from 3 and take the three intervals of 1,024 gaps at indices
500, 3,000 and 6,000. Use shifts zero and one on each, with
\(m=128\). After 128 integer absolute folds the six words have
binary rank six on just the central 16 positions starting at
offset 384. All 128 earlier rows have rank seven with the constant
on the first 768 positions. All 63 nonempty XORs pass the mass
tests on all full residue classes of dates modulo each dyadic
stride up to 128, giving 16,065 tests. No first failure is
assumed or observed by this local control.

    python3 -B 04-computation/experiments/gilbreath_folded_cone_rank.py
    python3 -OB 04-computation/experiments/gilbreath_folded_cone_rank.py
