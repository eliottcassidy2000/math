# Rule 30 center words from a moving left block and a seven-site observer

**PROVED, with finite integer certificates.** The number of possible
pairs of adjacent temporal columns of length \(n\), over all Rule 30
initial configurations, is \(O((282/125)^n)\). In particular the
topological entropy is at most \(\log_2(282/125)<1.174\) bits per tick.
For a prescribed center word, unknown initial cells to its right
can leave ambiguity to its left. We give uniform and moment bounds
on this ambiguity.

**CONDITIONAL for the single seed.** A spatial entropy rate above
0.29 on the left in even one limiting empirical row distribution
would prove center nonperiodicity and exclude automatic computation.
At full left rate the temporal entropy is at least \(3/4\) bit per
tick. Sublinear information shared between left and right, in addition
to full left rate, would give normality. The seed hypotheses are open.
The automatic obstruction is much weaker than the
[official third question](https://github.com/WolframInstitute/Rule30PrizeKit#problem-3).

## The finite channel

Write \(x_t(j)\) for a Rule 30 cell, \(c_t=x_t(0)\),
\(e_t=x_t(1)\), and \(m_t=(1-c_t)e_t\). The bit \(m_t\) is the
visible part of the right neighbor. The western neighbor satisfies
\[
 x_t(-1)=c_{t+1}\oplus c_t\oplus m_t.
\]
Thus a length-\((n+1)\) center and \(n\) visible bits determine both
a pair of length-\(n\) columns and the launch block
\(x_0(-1),\ldots,x_0(-n)\). To see the latter, obtain each next
column to the left from its two known neighbors by the same inverse
identity, shortening the known time horizon by one. There is no
assumption on the east half. This is the [zero-run capacity read](../05-knowledge/results/cauchy_rule30_zero_run_boundary_capacity_20261211.md)
and the [clocked strip method](../05-knowledge/results/lagrange_rule30_alternating_center_boundary_capacity_20261211.md)
with an arbitrary center driver. Compare the [prize submissions](https://www.wolframcloud.com/obj/rule-30-prize/Agents/submissions)
R30-20261204-2d9ea1 (one-column channel), R30-20261126-3c2c76
(adjacent columns), and R30-20261206-7053ef (width-five second moment).

Track the seven cells at positions 1 through 7 as a seven-bit number
\(z\), least significant bit first. At each tick allow a free eighth
bit \(b\), even if these choices cannot coexist on an actual trajectory.
The successor for center \(a\) is
\[
 ((2z+a)\ {\rm XOR}\ (z\ {\rm OR}\ \lfloor z/2\rfloor\
                  {\rm OR}\ 64b))\bmod128.
\]
A deterministic state \(S\) is the set of possible \(z\)'s. Start at
the full set. For each allowed label \((a,m)\in\{(0,0),(0,1),(1,0)\}\),
keep precisely those \(z\in S\) with \((1-a)(z\bmod2)=m\), then take the
union of both successors over those \(z\). The empty set is dead. There
are 65,798 reachable live sets.

Let \(A_a\) act on a vector \(v\) on live sets by adding the values
at the successors for each possible \(m\), with \(v(\varnothing)=0\).
Distinct labels count separately even if the successors coincide.
For center word \(w\), \(V_S(w)=(A_{w_1}\cdots A_{w_n}{\bf1})_S\)
counts distinct visible words, by determinism. Write \(V(w)\) at the
initial state. This is a relaxation of the physical count. In particular
the imposed path at the eighth site need not itself come from Rule 30.

## Moment transfer without a product of copies

Fix \(q\ge1\), a tilt \(z>0\) and block length \(L\). The positive
vector test is
\[
 \sum_{u\in\{0,1\}^{L}} z^{|u|_1}(A_u v)_S^q
       \ \le B v_S^q \qquad\text{at every live set}.                 \tag{1}
\]
Then
\[
 \sum_{w\in\{0,1\}^n} z^{|w|_1}V(w)^q=O(B^{n/L}).
\]
To prove this, form the vector \(f_n\) whose \(S\) coordinate is the
weighted \(\ell^q\) norm of \(V_S(w)\) over length-\(n\) words.
For a fixed first block \(u\), Minkowski bounds the norm over all
continuations of the weighted path sum by \((A_u f_n)_S\).
Sum its \(q\)-th power over \(u\) with the block tilt. If \(f_n\le C v\)
then \(f_{n+L}\le C B^{1/q}v\). There are only \(L\) starting remainders.
For \(q=\infty\) use the maximum over \(u\) of \(A_uv\le Bv\) with
no tilt. The conclusion is \(\max_w V(w)=O(B^{n/L})\).
Grouping ticks forces a single block of center bits to be used across
all the possible visible histories before applying the norm bound.

The [checker](../04-computation/experiments/rule30_eastern_moments.py)
certifies the following rational parameters by integer arithmetic.

| \(q\) | \(L\) | \(z\) | \(B\) |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 282/125 |
| 1 | 1 | 3/10 | 1453/1000 |
| 1 | 1 | 13/4 | 4601/1000 |
| 2 | 1 | 1 | 322/125 |
| 5 | 6 | 1 | 4096 |
| \(\infty\) | 6 | 1 | 167/50 |

The first row bounds adjacent words by \(2\sum_w V(w)\), with the
factor two for the final center bit. For any fixed window take the
two columns at its right end and lengthen their observed times by the
window width. The same inverse rule determines the window. This
proves the entropy bound since finite spatial cylinder partitions
generate the topology and the added time is constant for each partition.

## Consequences at the seed

Average the point masses of the first \(N\) **rows** of the single-seed
orbit, keeping spatial site zero fixed. Take any weak subsequential
limit \(\mu\). It is time invariant by telescoping. No spatial
invariance is presumed. Under \(\mu\) let
\[
 L_n=(x_0(-1),\ldots,x_0(-n)),\quad C_n=(c_0,\ldots,c_{n-1}),\quad
 \alpha=\limsup_n H(L_n)/n,\quad h=\lim_n H(C_n)/n,\quad p=\mu(c_0=1).
\]
All logarithms and entropies are in bits. Stationarity gives the limit
for \(h\) by subadditivity. For every finite certificate (1),
\[
 q\alpha\ \le\ (q-1)h+\frac{\log_2 B}{L}-p\log_2 z .                \tag{2}
\]
Indeed \(H(L_n)\le H(C_n)+1+\mathbb E\log_2 V(C_n)\) by the inverse
read. Nonnegativity of relative entropy against probabilities
proportional to \(z^{|w|_1} V(w)^q\) gives (2) on dividing by \(n\)
and taking the limsup. The maximum certificate and the fifth moment
give respectively
\[
 h\ \ge\ \max\left\{\alpha-\tfrac16\log_2(167/50),\
                              (5\alpha-2)/4\right\}.
\]

* If one such \(\mu\) has \(\alpha>0.29\), then \(h>0\). The
  actual center word must contain at least \(2^{nh}\) distinct
  factors at each length \(n\), since each positive-mass word
  occurs and \(H(C_n)\ge nh\). This implies Prize 1. A base-\(k\)
  automatic word has only \(O(n)\) factors of length \(n\). Indeed
  cut it into aligned blocks of length \(k^j\in[n,kn)\). Each block
  is specified by the finite state after the high digits, with leading
  zeros allowed. Any length-\(n\) factor is determined by two such
  blocks and the offset. Thus automatic center computation would
  also fail. This leaves open whether a general machine can
  decide the center bit in time sublinear in its index.
* At \(\alpha=1\), \(h\ge3/4\) and the tilted rows give
  \[
   \frac{\log_2(1453/2000)}{\log_2(3/10)}
   \le p\le
   \frac{\log_2(4601/2000)}{\log_2(13/4)},
  \]
  approximately \(0.265385\) and \(0.706845\). If the hypothesis
  holds for every limit, all subsequential black frequencies lie
  there.
* Put \(R_n=(x_0(0),\ldots,x_0(n))\). If \(\alpha=1\) and
  \(I(L_n;R_n)=o(n)\) for every limit, then
  \(H(C_{n+1})\ge H(L_n\mid R_n)\), since \(C_{n+1},R_n\) recover
  \(L_n\) by simulating the right half with the known center boundary.
  Hence \(h=1\) for every limit. Every length-\(n\) temporal block
  then has uniform probability by subadditivity and the entropy
  maximum. Compactness gives normality and therefore Prize 2.
  This last implication only uses left permutivity.

The row-average limit precedes the block-length limit. The original
seed alone has zero launch entropy, and a fixed finite sample also
has rate zero as block size tends to infinity. Even center normality
would not prove the official machine lower bound.

## Replay and scope

    python3 04-computation/experiments/rule30_eastern_moments.py
    python3 -O 04-computation/experiments/rule30_eastern_moments.py

Python 3 with NumPy is sufficient. Floating point iteration only proposes
the integer vectors. Each inequality uses all live sets, all driver
blocks, both far inputs, and integer powers after clearing denominators.
The bit orientation is tested by a separate set-of-sites evolution for
512 rows. For starts \(0\le t<65{,}536\), at length 12 both the
left launch block and center temporal block attain all 4,096 words.
At length 16 they attain respectively 41,546 and 41,133 words.
The first 65,536 center entries contain 32,877 ones. These finite
observations impose no lower bound on \(\alpha\) or \(h\).

## An independent constraint on the spatial hypothesis

**PROVED.** Write \(B_n=H(x_0(1),\ldots,x_0(n))\) under the same
time-invariant law. Then
\[
            \max\{H(L_n)-1,H(C_n)\}\le B_n+B_{2n}.
\]
Supply sites \(1,\ldots,2n\) at time zero and sites \(1,\ldots,n\)
at time \(n\). In descending order \(j=n,\ldots,1\), the latter bit
at \(j\) determines the launch bit at \(j-n\). Indeed the coefficient
of that leftmost input is one under XOR by iterated left permutivity,
and all inputs to its right are already known. This recovers
\(x_0(-n+1),\ldots,x_0(0)\) and hence \(C_n\).
Recovering the last missing bit at \(-n\) costs at most one further
bit of entropy. Stationarity in time bounds the cost of the two supplied
blocks by \(B_{2n}+B_n\). No spatial invariance is needed.
Consequently \(\max(\alpha,h)\le3\limsup B_n/n\). A zero entropy
rate to the right would preclude the proposed positive left rate.
