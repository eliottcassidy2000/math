# Where one round of Nim loses a carry bit

For \(k=2^n,\ n\ge3,\ q=2^k,\ P=q+1\), write \(w(x)\) for minimum
signed binary weight modulo \(P\), \(w(0)=0\), and let \(U\) be
the unit group. Here is a single integer combining the chip move
with the near-doubling carry. The sign is read **before** merging
piles.
\[
        B=\sum_{x\in U}\left((-1)^{w(x^2)}+
                              (-1)^{w(3x^2/4)}\right).
\]

**PROVED.** The following bounds and congruences hold.
\[
 \begin{array}{ll}
 P\ \text{prime}:&B\equiv8k\pmod{16k},\\
 P\ \text{composite}:&B\equiv0\pmod{32k},\\
 n\ge33\ \text{in either case}:& |B|<2\varphi(P)\,P^{-1/40}.
 \end{array}                                                    \tag{1}
\]
Thus there is an exact bit to force. The cancellation in the last
line holds even on every translate of an individual square class.
It is a statement about magnitude, compatible with either residue.

The [height pairing](fermat-height-pairing.md) gives a second route.
Vary the multiplier on one branch independently of the displacement.
The resulting matrix has rank exactly the number of distinct prime
factors. At any composite at least a quarter of the anchored minors
supply an independent vector for the original matrix.

## The bit from the two branches

Let \(a=1_{U^2\cup3U^2}\) denote the [one-round Nim row](fermat-first-round-rank.md).
Each occupied pile has \(2^r\) chips, \(r=\omega(P)\). Set
\(G(x)=w(x)\bmod2\). Then as an integer
\[
           B=2^r\big(|\operatorname{supp}a|-
                        2|\operatorname{supp}(aG)|\big).
\]
At a composite the [orbit sign identity](fermat-carry-splitting.md#the-two-vectors-and-one-coefficient)
gives \(4k\mid|\operatorname{supp}(aG)|\).
Also \(8k\mid\varphi(P)/2^{r-1}\) since \(r\ge2\) and every local
\(p-1\) is divisible by \(4k\). This proves the second line.
At a prime \(B=2(M_k-1)\) with \(M_1=1,\ M_{2j}=M_j^2-2^{j+1}\)
from [the signed count](fermat-carry-splitting.md#both-the-support-size-and-the-rank-have-the-same-low-bit).
Here \(M_8=-31\) and induction gives \(v_2(M_k-1)=n+2\).
Indeed \(v_2(M_k+1)=1\) and the new subtracted power has strictly
higher valuation than \(M_k^2-1\).

## Uniform cancellation on actual square inputs

**PROVED using the signed-digit Fourier estimate.** At \(n\ge33\),
for every unit \(c\) and every pair of residues \(d,e\), put
\(F(x)=cx^2+dx+e\). For \(V=U\) or \(V=\mathbb Z/P\),
\[
           \left|\frac1{|V|}\sum_{x\in V}(-1)^{w(F(x))}\right|
                                      <P^{-1/40}.             \tag{2}
\]
In particular (1) follows by adding \(F(x)=x^2\) and
\(F(x)=3x^2/4\) for unit starts. With \(d=0\), (2) also holds
on the uniform distribution on \(e+cU^2\) because all fibers over
this translate have equal size.

Use normalized complex Fourier coefficients and set
\(f(x)=(-1)^{w(x)}\). The incoming [single-weight Fourier bound, §4](fermat-actual-alternation-bound.md#4-the-first-weight-of-each-block)
with its [finite interval certificate](fermat-carry-naf.md) gives
\[
        \sum_{t\bmod P}\frac{|\widehat f(t)|}{\sqrt{D(t)}}\le
          1152(k+3)2^{-0.025008 k},\qquad D(t)=P/\gcd(P,t).
\]
To transfer this estimate to quadratic probes one needs a relative
bound even on the unit fibers. For additive frequency \(t\) the
average phase of \(F\) on unrestricted starts has modulus exactly
\(1/\sqrt{D(t)}\). Indeed reduce to a primitive character modulo
\(D(t)\). After squaring the magnitude of the sum and grouping
by the input difference \(h\), the inner character in \(x\)
has coefficient \(2ch\) times a unit. Only \(h=0\) contributes.

For unit starts the average factors into local averages modulo
the prime powers \(p^a\parallel D(t)\) because reduction preserves
uniformity on units. At \(a=1\), omit zero from the complete sum
and use the triangle inequality to bound the normalized magnitude
by
\[
             (\sqrt p+1)/(p-1)
                  =p^{-1/2}(1-p^{-1/2})^{-1}.
\]
At \(a\ge2\), shifting \(x\) by multiples of \(p^{a-1}\)
kills all residue classes modulo \(p\) except the unique solution
of \(2cx+d=0\bmod p\). The sum over units is zero if this class
is zero, and otherwise equals the full sum before normalization.
Thus the loss is at most \((1-1/p)^{-1}\). Altogether the extra
factor in the Fourier estimate is bounded by
\[
 \prod_{p\mid P}(1-p^{-1/2})^{-1}
 \le 2^{3r/\sqrt{4k+1}} < 2^{0.000001 k},
\]
using \(p\ge4k+1,\ r<k/35\). Fourier inversion now gives (2),
since \(1152(k+3)<2^{n+12}\), \(n+13<0.000007 k\) and
\(P<2^{k+1}\). This estimate requires no squarefreeness.


## An exact adjacent count on the original row

**PROVED.** To count pairs of occupied inputs \(x,x+t\) for an
arbitrary unit \(t\), use the local nonsquare bits \(\epsilon_p\)
of 3 and \(\tau_p\) of \(t\), at each \(p\mid P\).
Write \(Q=\operatorname{rad}(P)\), \(I=\{0,\epsilon\}\), where
zero denotes the zero vector. Then the **integer** overlap is
\[
      \sum_x a(x)a(x+t)=\frac P Q
           \sum_{i,j\in I}\prod_{p\mid P}
           \left(\frac{p-1}4-[i_p=j_p=\tau_p]\right).
\]
The two marginal totals are both \(\varphi(P)/2^{r-1}\), so this
gives all four counts, including pairs meeting nonunits. Indeed at
one prime the signs of \(x,x+t\) on the \(p-2\) admissible inputs
each have sum \(-\chi_p(t)\), as \(-1\) is a square. Their product
has sum \(-1\) by the bijection \(x\mapsto x/(x+t)\) omitting
zero and one. Expanding the two local sign indicators gives the
displayed factor. Each CRT solution lifts \(P/Q\) ways.

In particular at a composite, each pair of prescribed sign vectors
on two unit inputs occurs, including any occupied class followed
by any omitted class. At a prime no class is omitted. Tripling and
doubling preserve the row, so on the displacement pair \(2x,2x+2\)
this counts the two potential center readings at \(2x+1\).

## Route to the one-round question

**OPEN.** One needs the second congruence of (1) for the actual unit
square inputs at every \(n\ge33\), independently of a factor count.
Even the weaker \(B\equiv0\bmod16k\) would do. The sign argument
in the proof uses the existence of two prime components. A bound
on the real discrepancy cannot supply that missing divisibility.

The following results distinguish what a proposed certificate must
retain. A row of the [one-round matrix](fermat-first-round-rank.md)
is fixed throughout.

| Operation | What survives | Limitation |
|---|---|---|
| [Project both translated Collatz branches](fermat-carry-splitting.md) | Two complementary idempotents. Each carries the same bit in the coefficient missing positions zero and one. | The raw weights have exactly the same additive ranks as support sizes at every width. |
| [Use one spatial Rule 90 edge](fermat-carry-splitting.md#one-spatial-carry-update-generates-the-entire-even-kernel) | Its projected shifts span the even kernel. A boundary change identifies the first missed prime. | The [explicit \(P^{0.1317}\) bound](fermat-first-round-turns.md) locates a change conditional on compositeness. |
| [Keep a half of the square starts](fermat-half-square-kernel.md) | Three nonadaptive reads after one mark produce a null vector. The same half count generates the entire kernel. | At a prime the three-read vector is constant. |
| [Use the first differing Pascal mask](fermat-first-round-masks.md) | Its exact location reflects ordinary carries between equal local depths. [Binary unions](fermat-half-square-kernel.md#all-words-determined-by-the-gcd) settle all words determined by the gcd. | The divisor data are an input to this coefficient formula. |
| [Pair complementary divisors](fermat-complementary-masks.md) | Every three-bit omission cancels. The four-bit test reaches degree \(k-4\) at \(F_5,\ldots,F_8\). | At \(F_6\) the first proposed quartic position misses and a second works. |
| [Compare a few linear masks](fermat-pascal-separation.md) | At squarefree widths two products separate quantitatively in the stated range. Three centered updates also cannot give a relation. | An arbitrary nonlinear carry or a long XOR is outside the theorem. |
| [Minimize support](fermat-mask-distance.md) | \(F_5\) has minimum 641, while at \(F_6\) imposing both symmetries raises the minimum above a known doubling-invariant witness. | The unrestricted \(F_6\) minimum is still open. |

## Predictions and outcomes

Before fetching beyond `5afd949051`, the anchor was the one-round
rank question, the secondary question was minimum support and the
extra probe was the least nonvanishing Pascal coefficient. The
prime control \(F_4\) forces any putative second vector to collapse.
The [failure of a quadratic mark at \(F_8\)](fermat-two-thirteens.md)
warned against identifying a kernel relation with a specific marked
orbit. The [two Collatz centers](fermat-collatz-centers.md) suggested
looking at adjacent inputs.

The predictions were a complementary column collapsing to all ones,
a square-root barrier to sparse relations, different minima at the
two thirteens, a local turn giving a global relation, exact local
pair counts, and a useful parity of square preimages. The first,
second, fourth, fifth and sixth appear in the results above.
There is also a particularly sharp [adjacent count on the half row](fermat-half-square-kernel.md#adjacent-half-counts-distinguish-two-components-from-three).
For the third, the two invariant minima are indeed different.
The unrestricted intervals still allow 641 at \(F_6\), so the
stronger prediction remains undecided.
