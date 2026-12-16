# Rule 30 time from the singular values of all binary cuts

**PROVED, with separate FINITE-EXACT and CONDITIONAL conclusions.**
On the [official reference machine](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30Problem3.lean)
each input \(n\) is binary, least significant digit first, without
padding, on one two-way tape. Zero has no digits. The head starts at
position zero. A step halts with a Boolean, or writes and moves left,
right or stays. Write \(q\) for the **number** of states, one more
than the kit's last state index. The alphabet size is unrestricted
and finite. Write \(T(n)\) for steps through the first halt.

For the single-seed center \(c(n)\), any exact machine needs at least
**19 steps on every input \(n\ge131072\)**. For a two-state machine
the mean time over the 23-digit inputs alone would exceed **85 steps**.
An all-scales hypothesis on the same observable gives a sharp
quadratic-in-digit-length lower bound. The [formal Prize 3](https://github.com/WolframInstitute/Rule30PrizeKit#problem-3)
asks to exclude every bound \(C(n+1)\), exponential in digit length.
It remains **OPEN**. The verbal and model-robust variants also remain
open. This note includes an example showing why even perfect singular
values at every cut cannot bridge that gap.

## Crossing transcripts with errors allowed

Let \(f\) be any Boolean target. Fix the \(L=2^{m-1}\) inputs with
exactly \(m\) digits, and a cut before cell \(k\), \(1\le k<m\).
Write
\[
 A_{ab}=(-1)^{f(L+a+2^k b)},\quad
 0\le a<2^k,\quad 0\le b<2^{m-1-k}.
\]
Let \(\lambda_i\) be the decreasing squared singular values of \(A\),
including zeros up to \(d=2^{\min(k,m-1-k)}\). Their sum is \(L\).
For \(r\ge0\) put \(B(r)=\sum_{i\le\min(r,d)}\lambda_i\),
indexing from 1. Let \(Z_k(n)\) count crossings of the cut.

**Claim.** Suppose the machine halts on this entire input set, making
at most \(E\) errors. If \(r\) complete crossing transcripts together
cover \(p\) inputs, then
\[
                    p-2E\le\sqrt{pB(r)}.                         \tag{1}
\]
In particular \(p\le B(r)\) for exact machines. To bound the number
of inputs with \(Z_k\le j\), take \(r=1+q+\cdots+q^j\).
The leading 1 can be omitted when every input must cross.

Use the sequence of states just after crossing, with **no output
bit** appended. The direction alternates. Each tape half, given its
initial digits and the states in which it was entered, can simulate
its own visits. Thus for a fixed complete transcript the inputs form
a rectangle. Every departure imposes only a test on the departing
side. The condition of halting on the last visit is a test on the
final side, and the answer depends only on that side. In particular,
the machine's signed output restricted to this rectangle, extended
by zeros, has rank one if the rectangle is nonempty. This also works
for an empty transcript. There is no timing message across the cut.
For related splicing and finite fooling sets see
[the crossing-sequence submission](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261203-9875c8)
and [the dyadic crossing bound](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261208-eb1931).

Sum these matrices over the chosen transcripts to get \(F\).
It has rank at most \(r\), squared Frobenius norm \(p\), and
\(\langle A,F\rangle\ge p-2E\). Projecting onto its column space
preserves the inner product. The projected \(A\) has squared norm
at most \(B(r)\), since in a left singular basis the diagonal weights
of the projection lie in \([0,1]\) and sum to at most \(r\).
Cauchy–Schwarz proves (1).

For an integer certificate use \(G=\sum_i\lambda_i^2=\|AA^\top\|_F^2\).
Center the list of \(\lambda_i\) at \(L/d\) and the indicator of its
first \(r\) positions at \(r/d\). Another Cauchy–Schwarz gives
\[
 B(r)\le \frac{rL+\sqrt{r(d-r)(dG-L^2)}}{d}\qquad(0\le r\le d).      \tag{2}
\]
For exact answers round this bound down. With errors, round it up
to a bound \(B\), then (1) yields
\(p\le\lfloor(B+4E+\sqrt{B^2+8BE})/2\rfloor\).
Finally
\[
 \sum_n T(n)\ \ge\ L+\sum_{k=1}^{m-1}\sum_{j\ge0}
             \#\{n:Z_k(n)>j\}.                                   \tag{3}
\]
Each move crosses at most one cut and the final halt costs a step.

A one-state machine cannot answer the actual center. At cut 1 the
two low digits and high parts 1 and 8 give a checkerboard on
\(2,3,16,17\). Take a run with the fewest crossings among these
four. With one state, its transcript is a prefix of the other three.
For the other input with the same final-side data, the final visit
must halt with the same answer, impossible.

## Exact time certificates on the center

A known flip among inputs at least \(2^{k-1}\) in a common residue
class modulo \(2^k\) forces every input of that class above the same
threshold to reach cell \(k\). All have the same nonblank digits
on \(0,\ldots,k-1\). This is the
[kit's head-cone lemma](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30Problem3Bounds.lean)
with the [all-scale test](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261214-d7f756).
The [existing center calculation](rule30-eight-center.md) through
\(2^{23}-1\) gives these exact counts of classes with a flip.

| \(k\) | 18 | 19 | 20 | 21 | 22 |
|---|---:|---:|---:|---:|---:|
| Classes | 262144 | 524281 | 1036387 | 1703933 | 1047938 |

The first entry is all classes, so the 19-step conclusion holds
on an infinite tail. Projection to smaller \(k\) gives
\(T(n)\ge\lfloor\log_2 n\rfloor+2\) throughout \(1\le n<2^{18}\).
On the 23-digit inputs the table forces at least the corresponding
fractions to cross each cut. This improves the \(j=0\) term in (3).
At cut 11 the Gram moment is \(17,172,272,960\). At every cut
\(dG\le2L^2\). Using the separate integer moments in (2) gives
the following lower bounds. The error column uses only the 23-digit
set with at most \(\lfloor L/10\rfloor\) wrong answers and drops the
flip certificates.

| States | Total steps, exact | Worst input, exact | Total steps, errors allowed |
|---:|---:|---:|---:|
| 2 | 360293297 | 86 | 211796511 |
| 3 | 265024365 | 64 | 156536965 |
| 4 | 227156352 | 55 | 134068169 |
| 8 | 173770657 | 42 | 104441521 |
| 16 | 146270193 | 35 | 87743022 |
| 64 | 119087015 | 29 | 72815627 |
| 256 | 102392781 | 25 | 61404357 |
| unrestricted | 92487376 | 23 | 58960995 |

For unrestricted states only the first crossing term is used.
Its exact total is optimal given these finite data alone. Store the low
digits read so far in the state. After each new digit, halt immediately
if all sampled inputs with the resulting nonblank prefix agree.
If a blank is read, answer for the unique input of that length.
On 23-digit inputs this uses one step plus exactly the number of
cuts forced by the flip test. At most 23 digits ever need to be stored,
so this is a finite-state construction for the sample, with arbitrary
answers beyond it. The seven unsplit classes at width 19 likewise
show that these data cannot force 20 steps on an entire infinite tail.
No such program for the infinite center sequence is asserted.

## Conditional growth and a sharp obstruction

**CONDITIONAL.** Suppose along an unbounded sequence of digit lengths
\(m\), uniformly in all cuts, \(dG/L^2\le 2^{o(m)}\). For any fixed
\(q\ge2\) and error fraction at most \(\epsilon<1/2\) on these inputs,
\[
  \frac1L\sum_n T(n)\ \ge\
     (1-2\epsilon-o(1))\frac{m^2}{4\log_2 q}.                     \tag{4}
\]
Indeed \(B(r)/L\le\sqrt{rG}/L\). For any fixed \(\delta>0\), at all
\(j\) with \(j\log_2 q\le\log_2 d-\delta m\), this gives
\(B(1+q+\cdots+q^j)/L\le2^{-\delta m/2+o(m)}\).
By (1) the fraction reaching at most \(j\) crossings is at most
\(2\epsilon+2^{-\delta m/4+o(m)}\). Sum (3), use
\(\sum_{k=1}^{m-1}\log_2 d=\lfloor(m-1)^2/4\rfloor\), then let
\(\delta\downarrow0\). With no errors a union bound across cuts
also gives this lower bound on a fraction tending to one of inputs.

**PROVED sharpness for exact answers.** Delete the fixed leading one
of \(n\) and let \(x_0,\ldots,x_{m-2}\) be the remaining digits.
Return the XOR of the products \(x_i x_{m-2-i}\) over
\(i<m-2-i\), with value zero on the empty input. At every cut the
shorter side's bits pair with distinct bits on the other side.
In the sign matrix two distinct shorter-side words have zero inner
product, by summing over any paired digit where they differ.
Hence \(dG/L^2=1\) at **every** scale and cut.

For each fixed \(b\ge1\) a one-tape machine with \(q=O(2^b)\)
states solves this example in \(m^2/(4b)+O_b(m)\) steps.
Scan right to the blank and erase the leading one. Collect up to
\(b\) outer digits into the state, erasing them as the head moves
inward. Sweep across the remaining word, reverse at the far blank
and consume \(b\) digits from that end, erasing them while updating
the parity against the stored digits in order. Collect the next
packet at this same end and sweep back. If either end runs out,
the unmatched packet is the central word, whose answer is a function
of the finite state. The states store a direction, a phase, a parity
and one word of length at most \(b\), with no separate index needed.
A full sweep on width \(w\) costs \(w+b+O(1)\) steps and removes
\(2b\) digits. Summing gives the bound, matching the leading constant
in (4) as \(b\) grows. Consequently even optimal cut moments alone
allow a polylogarithmic algorithm in the official machine model.

## One cut connects all three questions

For each \(m\), choose one cut \(k=k_m\), and set
\(D_m=L^2/G\), a number between 1 and \(d\). Here are two weaker
hypotheses with consequences for the other prizes.

* **Unbounded \(D_m\)** would exclude eventual periodicity, and even
  binary automaticity. A fixed automaton reading low digits first
  factors each row through one intermediate state, so its matrix rank
  is at most its state count. Reading high digits first gives the
  analogous column bound. Also \(D_m\le\operatorname{rank}(A)\)
  by Cauchy–Schwarz. A word eventually periodic with period \(p\)
  has rank at most \(p\) once the whole sample lies in its tail.
* **\(D_m\to\infty\)** would additionally prove color balance. Indeed
  \(\|A\|_{\rm op}\le G^{1/4}=\sqrt L\,D_m^{-1/4}\).
  Every prefix in the shell is a rectangle of full columns and a
  partial column. Its spin sum therefore has absolute value at most
  \(\sqrt{2} L D_m^{-1/4}\), by bounding each rectangle by the
  operator norm times the square root of its area. A geometric sum
  over earlier shells gives \(o(N)\) discrepancy at every endpoint
  \(N\). The same argument works on any fixed arithmetic progression,
  by splitting the two coordinates into residue classes modulo its
  step, with a constant depending on that step.

Even one large value has a time consequence. Put \(s=\log_2 D_m\).
Moving the cut by one digit changes \(D_m\) by at most a factor two.
To see this, split the tensor on the moved digit into two slices \(X,Y\).
One matrix stacks them vertically, the other horizontally, up to
permutations. Their fourth moments are
\(\|X^\top X+Y^\top Y\|_F^2\) and \(\|XX^\top+YY^\top\|_F^2\).
Both lie between the sum of the two individual moments and twice that
sum, by positivity and Cauchy–Schwarz. Consequently at distance \(h\)
the log of the effective rank is at least \((s-h)_+\).
For exact answers and fixed \(q\ge2\), along any subsequence with
\(s\to\infty\), this gives
\[
          \frac1L\sum_n T(n)\ \ge\
             (1-o(1))\frac{s^2}{\log_2 q}.
\]
Indeed take \(j\log_2 q\le s-h-\sqrt{s}\) in (1), using
\(B(r)/L\le\sqrt{r/D}\) at the new cut. All but \(O(2^{-\sqrt{s}/2})\)
of the inputs must cross more than \(j\) times. The two sides of
the resulting triangle of cut bounds both fit because
\(s\le\min(k,m-1-k)\). Its area is \(s^2\) up to \(O(s^{3/2})\)
lost to the margin and rounding. Thus a single central cut with
\(s=(1/2-o(1))m\) suffices for the exact leading constant in (4).

For the 23-digit center the central moment gives \(D_{23}>1024\).
The checker also tests the factor-two inequalities. Establishing
even unboundedness of these ratios for the singleton remains **OPEN**.

## Reproduction

The [checker](../04-computation/experiments/eight_rule30_prize_time.py)
uses the one-byte-per-bit file from the existing generator and checks
its SHA-256. All bounds are rounded by integer square roots. The
packed Gram calculation is also compared to direct signed dot products
at small cuts through nine digits. The paired-digit control attains
its minimal Gram moment on every cut through 13 digits.

    d=$(mktemp -d)
    c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 8388608 "$d/bits"
    python3 04-computation/experiments/eight_rule30_prize_time.py "$d/bits"
    python3 -O 04-computation/experiments/eight_rule30_prize_time.py "$d/bits"
