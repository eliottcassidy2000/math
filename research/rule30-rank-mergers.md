# An eight-way Collatz test for the effective rank of the Rule 30 center

**PROVED reduction with FINITE-EXACT controls.** On the single-seed
center, the following two limits are equivalent.

1. The effective rank of the signed binary time cut tends to infinity.
2. A four-read test tends to zero, using a recursively constructed
   family of eight-way Collatz preimages and sheared Rule 90 sums.
   The test can use only slightly more than linearly many XOR masks
   in the number of digits on each side of the cut.

The equivalence is universal for sign matrices. We prove the matching
lower threshold for universal tests of this form. **OPEN for the
actual seed.** The calculation below gives a small but positive
correlation on the first eight-way test. There is no proof here that
the limit is zero. In particular, the integer addresses in one
Collatz class have a common future under Collatz, with no corresponding
claim that their Rule 30 cells agree.

## What the test reads

Set \(S=2^k, Q=2^\ell, L=SQ\). We consider \(k,\ell\to\infty\),
in particular the balanced choice \(k=\lfloor(m-1)/2\rfloor\),
\(\ell=m-1-k\). Use
\[
 A_{xy}=(-1)^{c(L+x+Sy)},\qquad
 c(t)=x_t(0),\quad x_0(j)=[j=0],\quad
 x_{t+1}(j)=x_t(j-1)\oplus (x_t(j)\lor x_t(j+1)).
\]
The [crossing moment](rule30-crossing-moments.md) is
\(P=1/D=\|AA^\top\|_F^2/L^2\). The normalization matters because
the underlying bits and the real sign matrix have different ranks.

For independent random masks \(a,b\) on the two sides of the cut
with laws \(\mu,\nu\), define
\[
 R(\mu,\nu)=E_{x,y,a,b}
 A_{xy} A_{x\oplus a,y} A_{x,y\oplus b} A_{x\oplus a,y\oplus b}.
                                                               \tag{1}
\]
The origins \(x,y\) are independent uniform words. Every mask bank
is independent of the origin and of \(A\). Sampling operations count
mask choices, not the number of origins or the cost of generating the
center. Taking both masks uniform gives \(P\).

### A general criterion with an exact converse

Call a law positive here when all of its Walsh coefficients are
nonnegative. For example a mixture of laws of \(U\oplus U'\) with
conditionally independent identical draws has this property.
Use \(\widehat\mu(s)=E_a(-1)^{s\cdot a}\), binary dot product.

**Theorem.** For two sequences of positive laws on the growing axes,
\(P\le R(\mu,\nu)\). The equivalence
\[
                    P\to0\quad\Longleftrightarrow\quad R\to0     \tag{2}
\]
holds for **every** sequence of sign matrices if and only if, for
every fixed \(\epsilon>0\), each axis has only a bounded number of
Walsh coefficients above \(\epsilon\), uniformly in the width.
Their locations can change arbitrarily. This differs from suppressing
all nonzero modes. Compare the [fixed-block balance test](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-TABLE.md),
where a special set of most significant digits was exempted.

Fix \(\nu\), and let \(G(a)\) denote (1) with the row mask fixed.
For fixed \(x,a\) the inner average over \(y,b\) is a weighted sum
of squared Walsh coefficients of \(y\mapsto A_{xy}A_{x\oplus a,y}\)
with weights \(\widehat\nu\). Thus \(G(a)\ge0\), and \(G(0)=1\).
On the other hand for fixed \(y,b\) this is an autocorrelation in
\(x\). Consequently its normalized Fourier coefficients satisfy
\[
 \widehat G(s)\ge0,\quad \sum_s\widehat G(s)=1,\quad
 \widehat G(s)\le\widehat G(0)=R(\mathrm{unif},\nu).
\]
The same argument works with axes reversed. Writing
\(M_\mu(\epsilon)=\#\{s:\widehat\mu(s)>\epsilon\}\) gives
\[
 R(\mathrm{unif},\nu)\le R(\mu,\nu)
 \le\epsilon+M_\mu(\epsilon)R(\mathrm{unif},\nu).                 \tag{3}
\]
Apply this first with the other axis uniform, then with the chosen
law. Take the limits one axis at a time. This proves sufficiency.

For necessity suppose the row axis has arbitrarily many modes of
size at least \(\epsilon\) along a subsequence. Take a growing
number of these different characters, at most \(Q\), and distribute
them as evenly as possible among the columns of \(A\). By orthogonality
\(P\) is the sum of squared multiplicity fractions, tending to zero.
But \(R(\mu,\mathrm{unif})\) is the mean square, over \(a\sim\mu\),
of the average of those characters at \(a\), hence at least
\(\epsilon^2\). The other law can only increase this. Off this
subsequence use a Walsh matrix with equal repetitions on the longer
side. Its effective rank is the shorter dimension. Transpose for
the other axis.

## Building the masks by eight actual inverse branches

For \(T(x)=x/2\) at even \(x\), \(T(x)=(3x+1)/2\) otherwise,
write \(q_i(x)=T^i(x)\bmod2\) and \(s_j(x)=\sum_{i<j}q_i(x)\).
The exact doubling rule is
\[
             T^j(x+2^j z)=T^j(x)+3^{s_j(x)}z .                 \tag{4}
\]
Through step \(j-1\) the itinerary is unchanged, by induction.
Thus two inputs with the same endpoint and odd count still merge
after any common high extension. A shared endpoint alone can split
after extension. For example
\(T(1)=T(4)=2\), but \(T(3)=5\ne3=T(6)\).
This is the reason to keep the odd count.

Use the eight integers
\[
             H_1=\{64,80,85,104,106,113,136,140\}.
\]
All avoid multiples of three and have \(T^{11}(x)=2,s_{11}(x)=3\).
For every \(u\) prime to three enumerate
\[
 v=(2^a u-1)/3,\qquad w=(2^b v-1)/3,\qquad
 x=2^{14-a-b}w,\quad a,b\ge1,\quad a+b\le14 .
\]
Keep only integral \(v,w\) prime to three. The odd inverse steps
produce odd values, so \(T^{14}(x)=u\) with exactly two odd steps.
The counts depend only on \(u\bmod27\). In increasing order of
the 18 unit residues they are
\[
 10,12,9,9,8,11,11,12,9,9,8,12,11,12,10,10,8,11.
\]
Thirteen steps give only six at residue 25. Take the eight smallest
outputs per parent and iterate, giving
\[
 |H_r|=8^r,\quad d_r=14r-3,\quad H_r\subset[0,2^{d_r}),\qquad
 T^{d_r}(x+2^{d_r}z)=2+3^{2r+1}z.                               \tag{5}
\]
The bound on size of the integers follows from \(x<2^{14}u/9\).
Children of different parents have different images at step 14,
and the two odd positions recover \(a,b\) for a fixed parent.
Compare [THM-5259, pruned inverse tree](../01-canon/theorems/THM-5259-the-pruned-accelerated-collatz-tree-is-a-complete-binary-tree-with-edge-lengths-1-2-3-4-determined-modulo-27-and-the-mod-3-tower-laws.md).
Here the children have a common elapsed time and odd count.

An important loss bound for \(X\) uniform on \(H_r\) is
\[
      \max_z\Pr(X\equiv z\bmod 2^{14i})\le8^{-i}
                           \qquad(0\le i\le r).                  \tag{6}
\]
Indeed the first \(14i\) parity bits determine the last \(i\)
inverse choices once the earlier parent is given. For \(i=r\)
the integer itself is determined. Every prescribed low residue
determines those parities. The last \(i\) choices have conditional
probabilities \(8^{-i}\). The argument uses a fixed parent for each
test, so it requires no independence among the labels of different
branches.

## The Rule 90 step and the role of a random shear

Represent \(k\) bits by polynomials modulo \(z^k\), low bit first.
Take \(d_r\le k\). Recode a leaf by
\[
 W(x)_j=\bigoplus_{i\subseteq j}q_i(x)\quad(0\le j<k),
\]
where \(i\subseteq j\) denotes a binary submask. These are the edge
reads of repeated adjacent XOR, a Rule 90 cone in sheared coordinates.
This follows by expanding the binomial coefficients modulo two.
The [Collatz parity and Pascal conjugacy](collatz_27_127_rule90_conjugacy_and_single_board_odd_clock_obstructions_20261214.md)
uses the same map. For two leaves, the first differing bit of \(W\)
is precisely the first differing bit of their integers. Indeed if the
latter is \(j\), (4) gives an odd difference at time \(j\), and the
Pascal matrix is triangular with diagonal one.

Choose \(a(z)\) uniformly with constant coefficient one, then draw
independent \(X,X'\) uniform on \(H_r\). Use as one axis mask
\[
             a(z)\big(W(X)+W(X')\big)\pmod {z^k}.                \tag{7}
\]
Addition is XOR. Multiplication is a binary convolution, a polynomial
in the adjoint shift, equivalently in the adjoint of the sheared
Rule 90 operator. The same unit multiplies both leaves. The resulting
masks are addresses for (1). The affine identity (5) is asserted
for the leaves **before** this recoding.

For a nonzero frequency \(s\) with highest bit \(j\), average the
character in (7) first over the unit. If the difference polynomial
has lowest bit \(v<j\), the fair coefficient \(a_{j-v}\) toggles
the highest read and affects no lower read. It kills this term.
If \(v\ge j\) the leaves agree on their first \(j\) bits.
Positivity comes from the two independent leaf draws at each unit.
Hence
\[
  0\le\widehat\mu(s)\le
      8^{-\min(r,\lfloor j/14\rfloor)}.                          \tag{8}
\]
Any choice \(r\to\infty\), however slow, satisfies the criterion
for (2). Multiple levels are essential. A single eight-element set
under one fixed unit spans at most seven difference dimensions.
Even a growing leaf set with no shear is not justified by (8).

A quantitative bound is available with all units. Put \(\alpha=3/14\).
For a fixed positive opposite law and \(p=R(\mathrm{unif},\nu)\),
the total spectral mass \(\widehat G\) below bit \(J\) is at most
\(2^Jp\). Grouping terms by highest bit using (8), and splitting at
\(J=\lfloor\log_2(1/p)\rfloor\), gives
\[
             R(\mu,\nu)\le 8^{-r}+O(p^\alpha).
\]
Indeed the low levels cost at most a constant times
\(p\sum_{j<J}2^{(1-\alpha)j}\), plus the zero mode. Higher levels
cost \(O(2^{-\alpha J})\), with the floor \(8^{-r}\) charged once.
Thus any inverse-power decay of the measured correlation gives at
least the corresponding growth of the rank, since \(P\le R\).

## How many masks are needed?

**PROVED sharp threshold for universal testing.** On an axis with
\(k\) digits, a support budget \(b_k\) works for (2) precisely when
\(b_k/k\to\infty\). The other dimension must also grow. The claim
concerns tests working on every sign matrix, with independent positive
laws fixed before seeing the matrix. It makes no lower-bound claim
about algorithms for just one seed.

For the upper bound choose \(r\) growing so slowly that
\(d_r\le k\) and \(64^r=o(b_k/k)\). Use
\(n=\lfloor b_k/64^r\rfloor\) independent random units, retaining
a uniform mixture over the resulting list. Each unit contributes at
most \(64^r\) distinct masks and a nonnegative squared character mean
in \([0,1]\) at each frequency. The probability of a deviation
exceeding \(\eta\) at any frequency is at most
\(2^{k+1}\exp(-2n\eta^2)\). To see the single-frequency bound,
the log moment generating function of a centered variable in an
interval of length one has second derivative at most \(1/4\)
under every exponential tilt. Integrate twice and use the exponential
Markov inequality on the sum. Taking \(\eta=(k/n)^{1/4}\) proves
existence for all sufficiently large \(k\). The list can also be
chosen by finite search, without any efficiency assertion. The
uniform error tends to zero, so (8) gives the bounded-count criterion
at each fixed threshold. This uses a new independently chosen list
on each axis, with no coupling to the observed center.

For necessity suppose on a subsequence that \(b_k\le Ck\).
In \(\mathbb R^{b_k}\) form the unit vectors
\[
 u_s=(\sqrt{\mu(a)}(-1)^{s\cdot a})_{a\in\mathrm{supp}(\mu)} .
\]
Their pairwise inner products are \(\widehat\mu(s\oplus t)\).
If the criterion holds, for any fixed \(\epsilon>0\) a greedy
selection gives at least \(2^k/O_\epsilon(1)\) vectors with mutual
inner products of magnitude at most \(\epsilon\). Positivity is
used here. Select a small constant \(\gamma>0\) with
\(\gamma\log_2(e(C+\gamma)/\gamma)<1/2\) and put
\(j=\lceil\gamma k\rceil\). The \(j\)-fold symmetric tensor powers
of the selected vectors live in dimension at most
\(\binom{b_k+j-1}{j}\le 2^{(1/2+o(1))k}\).
But for \(n\) selected vectors the trace-squared bound on their
Gram matrix gives rank at least
\(n/(1+n\epsilon^{2j})\). Choose \(\epsilon\) small enough that
\(2\epsilon^{2\gamma}<1\). This contradicts the dimension bound.
The argument adapts the support obstruction of the dyadic balance
table to this different quantifier over matrices.

## What happens before scrambling the labels?

There is a separate, one-sided test using **literal** coalescence
at the sampled times. Partition the \(S\) low rows by
\((T^k(x),s_k(x))\). Every pair in a class meets after \(k\) steps
for **each** time column by (4). Put \(v_x=A_{x,*}/\sqrt Q\).
Then
\[
 P=\left\|\frac1S\sum_x v_x^\top v_x\right\|_F^2
 \le \frac1S\sum_{H}\frac1{|H|}
                 \sum_{x,x'\in H}\langle v_x,v_{x'}\rangle^2 .    \tag{9}
\]
This is Jensen over classes weighted by their sizes. The self-pair
term is \(o(1)\) unconditionally. Indeed the \(k\) parity bits
are a bijective code by (4), so the fraction with
\(s_k>3k/5\) is exponentially small by the concentration bound
above. At \(s_k=s\), the endpoint is at most
\(3^s x/2^k+\sum_{i=0}^{s-1}3^i\), by expanding the affine updates
and dropping denominators from the correction terms. Thus the
number of remaining classes is \(O(3^{3k/5})=o(2^k)\).
Only the actual off-diagonal correlations need to vanish for this
sufficient test. The converse fails for general matrices. Give
each class a separate Walsh row, using \(Q=S\). Class rows are
identical, so the right side is one. Yet each class occupies a
fraction at most \(\max_s\binom ks/2^k=O(k^{-1/2})\), so its
matrix purity, the sum of squared class fractions, vanishes.
This is why a proof of equivalence needs additional mixing.

## What one unmodulated family loses

There is a structural obstruction at **every** depth. In the parity
word of every leaf, the first \(r-1\) successive 14-bit blocks each
have weight two and the next 11 bits have weight three. Pull back
the \(r\) block parity tests through the inverse Pascal matrix. This
gives \(r\) independent linear forms annihilating every difference
\(W(X)+W(X')\). A single fixed unit in (7) just conjugates the
forms. If \(B\) is the resulting \(r\)-row binary matrix, take
\[
                    A_{xy}=(-1)^{(Bx)\cdot y_{[0,r)}}.
\]
For \(\ell\ge r\) this has \(D=2^r\), by equal multiplicities
and Walsh orthogonality. Yet every allowed row mask leaves its rows
unchanged, so (1) is identically one for **any** opposite law.
Unboundedly many unvaried levels therefore fail the converse. This
example is a synthetic sign matrix, with no assertion of realizability
by the singleton. The units in (7) remove exactly this kind of
obstruction in the limit.

## From eight-way samples to metagraph isomorphism classes

Take the same growing depth on the two axes, choosing units and
uniform XOR origins independently. Read the \(d\times d\) sign
matrix \(M\), \(d=8^r\), on the resulting lists of row and column
addresses. The address map on each list is injective. Conditional on
the lists, choose two rows and two columns independently with
replacement. Averaging the sign product gives
\(\operatorname{tr}((MM^\top)^2)/d^4\). Averaging also over the
origins and units gives **exactly** (1). Indeed adding the uniformly
random origin makes the first sampled address independent of the
difference, including when the two leaves coincide.

Encode \(M\) by the [double tournament and path gauge](rule30-rank-tiling.md).
This yields an unmarked, converse-merged staircase node on \(4d\)
vertices. Let \(J\) denote its diamond count and \(f\) its single-tile
distance from the transitive class. The formula there gives
\[
 R=\frac{8d^4-2d^2}{3d^4}-\frac1d-\frac{E J}{d^4}.
\]
For the unit laws above,
\[
 D\to\infty
 \quad\Longleftrightarrow\quad
 \frac{J}{\binom{4d}4}\ \xrightarrow{\Pr}\ \frac14
 \quad\Longleftrightarrow\quad
 \frac{f}{\binom{4d}2}\ \xrightarrow{\Pr}\ \frac12 .              \tag{10}
\]
Here \(D\) belongs to the full center cut. The random objects are
the **much smaller sampled tilings**. Indeed sample purity is
bounded between zero and one, so convergence of its mean to zero is
equivalent to convergence to zero in probability. The two quantitative
distance bounds in the linked proof give the other equivalence.
The weights on nodes must be their sampling probabilities, including
multiplicities. The unweighted set of observed classes loses those
probabilities.

## Checks on the single black seed

**FINITE-EXACT.** Use the [center generator](rule30-eight-center.md)
and run the [checker](../04-computation/experiments/eight_rule30_mergers.py).

    d=$(mktemp -d)
    c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 8388608 "$d/bits"
    python3 04-computation/experiments/eight_rule30_mergers.py "$d/bits"
    python3 -O 04-computation/experiments/eight_rule30_mergers.py "$d/bits"

The verifier enumerates the inverse step for all 18 residues, checks
four levels and several common high lifts, and checks the Pascal
transform both as an involution and by first differences. For an
independent mask count, a nonzero difference at valuation \(v\)
times a uniform unit is uniform on all words of valuation \(v\),
by triangular substitution. The checker compares this histogram
against direct convolution. It uses the full unit law at depth one
on the **row** axis and a uniform column mask.

| \(k\) | \(\ell\) | Actual \(D\) | Raw lower bound from (9) | Mean square excluding the identical leaf |
|---:|---:|---:|---:|---:|
| 11 | 9 | 410.270 | 2.493 | \(469043489/240518168576\) |
| 11 | 10 | 682.537 | 2.496 | \(470370871/481036337152\) |
| 11 | 11 | 1024.453 | 2.498 | \(3756423931/7696581394432\) |

The complete depth-one statistic includes the diagonal with
probability \(1/8\). On the largest shell it is
\(1103268051707/8796093022208\). The much smaller off-diagonal
entry in the table cannot be substituted alone in the upper bound
on \(P\). The Thue–Morse control gives \(R=P=1\). A rectangular
Walsh control with 64 columns gives \(D=64\).
These calculations use only the first \(2^{23}\) time bits.
No family of growing depths has been verified on that finite file.

### Every translated eight-by-eight tile at 23 digits

**FINITE-EXACT.** At \(k=\ell=11\), take the identity unit on
both sides and translate the two lists independently through all
\(2^{22}\) choices of origins. The resulting 32-vertex tournaments
have 91 distinct diamond counts, ranging from 7,968 to 9,736.
Thus at least 91 converse-merged isomorphism classes occur. Node
counts alone do not determine (10). The corresponding Gram moments
range from 632 to 2,400 and sum to 4,026,627,328. A direct four-bit
XOR calculation using packed bit rows gives the same sum.

There are \(8^4=4096\) ordered choices per tile. Exactly
\(4096-(8\cdot7)^2=960\) have a repeated row or column and contribute
one. Removing only these gives the exact mean sign
\[
  \frac{4026627328-960\cdot2^{22}}{3136\cdot2^{22}}
      = \frac{373}{51380224}.
\]
Thus \(49.999637\%\) of the nondegenerate ordered rectangles in
this sample have odd XOR, rounded to six decimal places. They
overlap heavily. This is neither an independent-trials estimate
nor an asymptotic result. The single-unit obstruction above is
particularly relevant to interpreting it. The translated-tile
calculation requires NumPy.

### Consequences and limit of the method

Even one subsequence with \(R\to0\) would prove nonperiodicity
since each fixed eventual period bounds the rank on all sufficiently
late shells. Along all shells it would also give [uniform Fourier
cancellation](rule30-rank-wedge.md#separating-periodic-components)
and hence balance. The [one-tape bound](rule30-crossing-moments.md#one-cut-connects-all-three-questions)
would be at least \((1-o(1))(\log_2(1/R))^2/\log_2 q\) steps on
average in a shell whenever \(R\to0\), for a fixed exact machine
with \(q\ge2\) states. Even maximal effective rank on all cuts is
compatible with a digit-pair function computable in quadratic time
in the digit length, as shown there. This route alone cannot prove
[Prize 3](https://github.com/WolframInstitute/Rule30PrizeKit#problem-3).

What is missing for the actual center is a bound on the **signed**
sample average at growing depth. The inverse tree supplies addresses,
the Rule 90 recoding supplies control of masks, and the metagraph
preserves the statistic. None of these forces cancellation of the
nonlinear Rule 30 terms. See the [short-current criterion](rule30-rank-current.md)
for a test of those terms on the physical orbit.
