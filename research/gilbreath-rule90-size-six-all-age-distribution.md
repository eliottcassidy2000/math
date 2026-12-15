# Exact first failures for one size-six defect in Gilbreath’s difference triangle

**PROVED for all front lengths.** An explicit binomial transform gives every
binary left word that lets a single size-six defect reach the edge. The first
failure age counts settle paired halving, the all-age formula and the corrected
asymptotic in the [October size-six analysis, §9](../05-knowledge/results/gilbreath_alphabet_three_size_six_20261019.md).
The exact limiting risk is about 1.089779 times the first-front risk in its
fair binary model. **OPEN for consecutive primes.** Prime half-gaps are
unbounded, and this calculation applies to one prescribed defect.

## From absolute differences to a finite-age question

Start with the row
\[
 (1,2w_1,\ldots,2w_L,6,2u_1,2u_2,\ldots),
 \qquad w_i,u_i\in\{0,1\},\quad F=L+1.
\]
Apply adjacent absolute differences repeatedly. Divide the even tail by two.
The leading 1 changes exactly when its normalized neighbor first exceeds 1,
one update after that neighbor appears. The normalized defect is 3.

For a zero right tail, let \(\tau\) be the least \(j\ge0\) at which that
neighbor exceeds 1 at time \(L+j\), or infinity if it never does. The
[alphabet-three extension theorem and zero-run formula, §§3–5](../05-knowledge/results/gilbreath_alphabet_three_size_six_20261019.md)
give two useful facts.

* If the right tail begins with \(R\) zeros before its first 1, failure occurs
  precisely for **finite** \(\tau\le R\). Hence independent fair right bits
  give conditional risk \(2^{-\tau}\), with \(2^{-\infty}=0\).
* Write \(a_i\) for the bit the front encounters at step \(i\). The
  right-to-left Pascal transform
  \[
  a_i=\sum_{h=0}^{i-1}\binom{i-1}{h} w_{L-h}\pmod2,
  \qquad 1\le i\le L
  \]
  is unit triangular in the reversed word. It is a bijection. With
  \(v_0(j)=3\) for \(j\ge0\), compute age sequences by
  \[
  v_i(-1)=a_i,\qquad v_i(j)=|v_i(j-1)-v_{i-1}(j)| .
  \]
  Then \(\tau\) is the first index where \(v_L(j)\ge2\).

Here adjacent XOR is the restriction of Rule 90 to one parity class of its
space-time diagram, with consecutive reachable sites reindexed as neighbors.
The full integer dynamics matter. For instance the ternary prefix
`002120` has first 2s at ages 2 and 4 under the two next boundary bits.
The [October stopping note, §4](../05-knowledge/results/gilbreath_paired_halving_frontier_20261019/GILBREATH_PAIRED_HALVING_STOPPING_NOTE.md)
shows why local pair constraints and even an entire parity trace miss the
reachability issue. We retain the first 1 of the front and follow individual
2s from then on.

## The distribution and its witnesses

Write \(A_r(L)\) for the number of length-\(L\) front words of first age
\(r\). This uses length \(L=F-1\) in place of the October distance argument.
Use \(\nu(n)=v_2(n)\) and let \(s_2(n)\) count set bits. For \(r>0\) put
\(q=2^k\le r<2^{k+1}\) and \(v=\nu(r)\). Then
\[
 \boxed{A_0(L)=L+1,\qquad
 A_r(L)=C_r\left\lfloor\frac{L+q}{2q}\right\rfloor,\qquad
 C_r=(2^v-1)\,2^{k+1-s_2(r)-v}.}
\]
The remaining \(2^L-\sum_{r\ge0}A_r(L)\) front words have infinite age.
All odd-age counts vanish. The coefficients for ages 2, 4, 6, 8, 10, 12,
14 are respectively 1, 3, 1, 7, 2, 3, 1, agreeing with the seven prior
fixed-age certificates.

More precisely, the all-zero front has age 0. For every other front let
\(m\) be the **one-based** position of its first 1. There is one age-zero
word for each \(1\le m\le L\), the word having this 1 alone. For each
\(r>0\) there is exactly one word with first 1 at \(m\) and first age \(r\)
if and only if
\[
 m\mathbin{\&}r=0,\qquad \nu(m)<\nu(r),\qquad
 q(1+\lfloor m/q\rfloor)\le L .                                      \tag{1}
\]
Here \(\&\) denotes bitwise AND. The word is given over \(\mathbb F_2\) by
\[
 \sum_{i=1}^L a_i X^{i-1}\equiv X^{m-1}+X^m B_{m,r}(X)\pmod{X^L},
 \qquad
 B_{m,r}(X)=\sum_{\substack{0\le h<r\\m\mathbin{\&}h\ne0}}(1+X)^h .  \tag{2}
\]
For example \(m=2,r=4\) gives \(B=(1+X)^2+(1+X)^3=X+X^3\).
At length 4 the witness is `0101`. At length 6 it is `010101`.

## 1. Odd first position makes each surviving 2 traceable

Before the first 1, each zero boundary applies prefix XOR in units of 3.
Starting with the constant 3, the first 1 exchanges states 1 and 2 each
time it encounters a 3. Thus
\[
 v_m(j)=1+\left[\binom{m+j}{j}\text{ odd}\right]
       =1+[m\mathbin{\&}j=0].
\]
Indeed the prefix sums have generating function
\((1+z)^{-m-1}\) over \(\mathbb F_2\), and the binary binomial criterion
follows by expanding \((1+z)^n\) as a product of \(1+z^{2^i}\) over the
set bits of \(n\).

Suppose \(m\) is odd. Every 2 is followed immediately by 1. This property
is invariant, and each new 2 must have been a 2 at **that same index**.
To see it, a binary running state can reach 2 only by reading a 2 from
state 0. Reading the following 1 then forces state 1. These transitions
exhaust all ways to create a 2.

Fix any candidate index \(j\) with \(m\mathbin{\&}j=0\). At every step
there is exactly one bit preserving its 2. The state just before reading
that 2 is binary, since the preceding input cannot be 2. At \(j=0\)
it is the boundary bit itself. In either case making it 0 requires the
boundary bit to equal the parity sum of the input prefix of length \(j\).
With this bit, the output parity at \(i<j\) is the sum of input parities
at \(i<h<j\). Iteration of this **strict suffix sum** gives the unique
bit at step \(m+t\), \(t\ge1\),
\[
 \sum_{h<j}\binom{h}{t-1}(v_m(h)\bmod2).
\]
For each \(h\), the coefficient counts the choices of \(t-1\) strictly
increasing indices below \(h\). This is exactly coefficient \(X^{t-1}\)
of \(B_{m,j}\). A finite continuation can keep several 2s alive when
their forced words have the same prefix. To compute the first age we must
choose the least of those indices.

## 2. The first distinguishing coefficient

Take distinct candidates \(j,j'\) and let \(p=2^{\nu(|j-j'|)}\), the
lowest bit where they differ. Bit \(p\) of \(m\) is zero, and \(p\ge2\).
We claim
\[
 \operatorname{ord}_X(B_{m,j}+B_{m,j'})=d(p)=p-1-(m\bmod p).             \tag{3}
\]

Partition \([0,j)\) into blocks in descending order of the set bits of
\(j\). A block of length \(u\) starts at the sum \(D\) of the larger bits,
so \(D\mathbin{\&}m=0\). With \(Y=1+X\), the block contributes
\[
 Y^D\left(X^{u-1}+X^{u-1-(m\bmod u)}\right).
\]
In fact the sum of \(Y^h\) over \(0\le h<u\) is \(X^{u-1}\). Restricting
to \(h\mathbin{\&}m=0\) gives the product of \(1+Y^b=X^b\) over free
bit values \(b<u\), whose exponents sum to \(u-1-(m\bmod u)\). Subtract
in characteristic two. Since \(m\) is odd and \(u\ge2\), the two exponents
are distinct.

The unique length-\(p\) block contributes order \(d(p)\). For any
larger block, the exponent counts the free bit values below its length
by their sum, including the additional free bit \(p\), so its order is
at least \(d(p)+p\). Smaller blocks occur on both sides with starts
congruent modulo \(p\), hence their difference is divisible by \(X^p\)
since \(Y^p=1+X^p\). This proves (3).

Therefore the first distinguishing front position is
\[
 T_m(p)=m+1+d(p)=p(1+\lfloor m/p\rfloor).
\]
These positions strictly increase with the free bits \(p\). At length
\(L\), two candidates give the same continuation exactly when they
agree on every bit with \(T_m(p)\le L\). The least representative is
obtained by clearing all higher bits. Its highest set bit \(q\), if any,
must satisfy \(T_m(q)\le L\), and this suffices. This proves (1) and
(2) for odd \(m\), including the empty choice of set bits giving age 0.

## 3. Even first positions reduce to odd ones

If \(m\) is even, the row just after its first 1 consists of duplicated
pairs \((x,x)\), where the sequence of \(x\)'s equals the row for
\(m/2\). For \(x\in\{0,1,2\}\), reading \((x,x)\) from state 1
produces \((|1-x|,1)\), so boundary bit 1 makes the entire row binary
permanently. Boundary bit 0 produces \((x,0)\) for every pair. The next
boundary bit, say \(b\), then produces a doubled row because reading
\((x,0)\) from state \(c\) gives \((|c-x|,|c-x|)\). The values on this
doubled row are exactly one ordinary update with boundary \(b\) at the
smaller scale. A final unpaired step with bit 0 still doubles the first
age.

Consequently every survivor must have zeros at odd positions after
\(m\). Reading only even positions reduces to first 1 at \(m/2\), length
\(\lfloor L/2\rfloor\), and half the original first age. Iterating with
\(s=2^{\nu(m)}\) reduces to odd first position \(m/s\). Since positive
ages there are even, the original age must be divisible by \(2s\).
Condition (1) follows by scaling the highest bit and its distinguishing
position by \(s\). Formula (2) follows by grouping the summands into
blocks of length \(s\), which gives
\[
 B_{m,r}(X)=X^{s-1}B_{m/s,r/s}(X^s).
\]
Thus all continuations of finite first age have been accounted for.

## 4. Multiplicities, annihilation and total counts

Write \(m=2a q+y\), \(0\le y<q\), since bit \(q\) of \(m\) must be
zero. The deadline \((2a+1)q\le L\) gives the floor factor. Among the
lowest \(v\) bits, \(y\) has any nonzero pattern, and among the remaining
bits below \(q\) it has \(k+1-s_2(r)-v\) free bits. This is exactly
\(C_r\). At age 0 only the first 1 and the all-zero exception remain.
This proves the displayed distribution.

For odd \(m\), the distinguishing positions are even. At even length,
any two surviving indices therefore demand the same next bit. The opposite
bit removes all 2s. For even \(m\), at even length every surviving row
consists of duplicated pairs and boundary 1 removes every 2. A binary
row remains binary. This proves the [even-front annihilator hypothesis](../05-knowledge/results/gilbreath_paired_halving_frontier_20261019/GILBREATH_PAIRED_HALVING_STOPPING_NOTE.md)
for every nonzero front of even length. The all-zero parent still contains
a 3 at age 0 and has no binary child.

The total \(A(L)\) of **nonzero** fronts with finite age satisfies
\[
 A(0)=0,\qquad A(L)-A(L-1)=\frac{3^{\nu(L)}+1}{2}\quad(L\ge1).
\]
Indeed the positive-age counts increase only for \(q=2^{\nu(L)}\).
The sum of \(C_r\) for \(q\le r<2q\) counts assignments of each of
the \(k\) lower bits to \(y\), to \(r\), or to neither, with the lowest
used bit assigned to \(y\). By symmetry the count is \((3^k-1)/2\).
Add one age-zero word. In particular \(A(2^k)=3^k\) by summing or
induction, proving the [two-color branch law’s observed increments](../05-knowledge/results/cauchy_gilbreath_size_six_dyadic_two_color_branch_law_20261212.md).
The largest finite age for \(L\ge1\) is twice the top bit of \(L\)
minus two, consistent with [Nemenyi’s sharp delay theorem](../05-knowledge/results/nemenyi_gilbreath_exact_ternary_age_period_sharp_delay_20261212.md).

## 5. A deterministic test on any finite row

The same witnesses decide more than the fair model. Suppose a row begins
with 1, a binary left word in units of 2, a 6, and any finite string of
\(0,2,4\). Let \(R\) count the initial zeros of that string, including the
entire string if it is all zero. The leading 1 fails inside the triangle
on this prefix **if and only if** the front is one of the witnesses above
with finite \(r\le R\). Its first failure is at update \(L+r+1\).

Indeed the first \(R\) appended zeros test precisely the initial ages
0 through \(R\), since each successor uses only itself and its right
neighbor. If those ages are safe, appending a normalized 1 or 2 preserves
safety by the alphabet-three extension theorem, since the prefix contains
a 3 and thus is nonzero. Every later normalized 0, 1 or 2 also preserves
safety by the same theorem, since the rightmost nonzero entry stays 1 or 2.
This statement applies inside an actual prime triangle whenever the row
has this form. It gives no control across an additional 6 or larger entry.

## 6. Exact risk in the fair binary model

Let \(p_6(F)\) be the probability of failure with independent fair bits
on both sides. By the zero-run formula and the Pascal bijection,
\[
 p_6(F)=2^{1-F}\left(F+\sum_{r>0} A_r(F-1)2^{-r}\right).
\]
All positive-age counts are unchanged from even \(L\) to \(L+1\).
Thus \(p_6(F)-F2^{1-F}\) halves from every odd \(F\) to \(F+1\).
Write \(q_r=2^{\lfloor\log_2 r\rfloor}\) and
\[
 C=\sum_{r\ge1}\frac{C_r}{q_r}2^{-r}.
\]
Because \(C_r\le q_r\le r\), replacing the floor by
\(L/(2q_r)\) costs at most \(1/2\) per term before weighting. Hence
\[
 \left|2^F\big(p_6(F)-F2^{1-F}\big)-C(F-1)\right|
 \le \sum_{r>0} C_r2^{-r}\le2,\qquad
 \lim_{F\to\infty}\frac{p_6(F)}{F2^{1-F}}=1+C/2.
\]
The ratio begins **1.089779108332997317…**. The tail after age 80 is
at most \(2^{-81}\) for this ratio. This proves the corrected linear
law while [HYP-9163’s logarithmic law](../05-knowledge/hypotheses/HYP-9163-gilbreath-size6-excess-dyadic-law.md)
remains refuted.

## 7. Exact contribution of each left wall

The [original decomposition, §3](../05-knowledge/results/gilbreath_size6_extinction_20260926.md)
uses \(z\) zeros between the defect and the rightmost 1 of the normalized
left word. Write \(W_z(F)\) for the contribution called \(c_z(F)\) in
[HYP-9163, items 2–3](../05-knowledge/hypotheses/HYP-9163-gilbreath-size6-excess-dyadic-law.md),
to distinguish the class \(z=6\) from the total scaled excess. The left
wall gives \(m=z+1\) by triangularity of the reversed Pascal transform.
The all-zero left word has no wall and contributes only to age 0. Thus
\[
 2^F\big(p_6(F)-F2^{1-F}\big)=\sum_{z\ge0}W_z(F).
\]
For \(m=z+1\le L\), let \(P_m(L)\) consist of powers of two \(p\) with
\[
 p>2^{\nu(m)},\qquad m\mathbin{\&}p=0,\qquad
 T_m(p)=p(1+\lfloor m/p\rfloor)\le L.
\]
By (1), the positive first ages for that wall are exactly the sums of
nonempty subsets of \(P_m(L)\). Indeed all their bits must be free above
the lowest set bit of \(m\), and the deadline for the highest implies
every lower deadline. Each age occurs once. Consequently
\[
 \boxed{W_z(F)=2\left(\prod_{p\in P_m(L)}(1+2^{-p})-1\right)}.
\]
Set \(W_z(F)=0\) for \(m>L\). The case \(m=L\) has no eligible bits
either, so \(W_z(F)=0\) whenever \(z>F-3\).

If \(2^k<F\le2^{k+1}\), \(k\ge2\), the wall \(m=1\) gives all positive
even ages below \(2^{k+1}\). The walls \(m=2,3\) each give all positive
multiples of 4 below that bound. Summing the resulting geometric series,
\[
 W_0(F)=\frac23(1-4^{-(2^k-1)}),\qquad
 W_1(F)=W_2(F)=\frac2{15}(1-16^{-(2^{k-1}-1)}).
\]
The first formula also gives \(W_0(3)=W_0(4)=1/2\).

For every power of two \(D\) and \(1\le F-D\le D\),
\[
 W_{z+D}(F)=W_z(F-D)\quad(z\ge0).
\]
Both sides vanish if \(m>L-D\). Otherwise \(m\le L-D<D\), so adding
\(D\) preserves the lowest set bit of \(m\) and sets the previously free
bit \(D\). No bit at least \(D\) is eligible on either side. For every
smaller bit \(p\), \(T_{m+D}(p)=D+T_m(p)\), proving equality of the
two products. The range is sharp for every \(D\ge2\). At \(F=2D+1\),
\(z=0\), the unshifted set has bits 2 through \(D\) in powers of two,
while the shifted set replaces \(D\) by \(2D\). For example
\(W_4(9)=261/512\) differs from \(W_0(5)=21/32\).

## FINITE-EXACT checks

Run from the repository root with the Python standard library.

```sh
python3 04-computation/experiments/gilbreath_rule90_size_six.py
python3 -O 04-computation/experiments/gilbreath_rule90_size_six.py
```

Both modes check every one of the 16,383 physical binary left words of
lengths 0 through 13. The direct implementation appends the normalized 3
and evolves the fixed-width strip against zero until failure or exact
state repetition, without a period bound. Direct shrinking triangles
also check the first failure update in all 41,391 rows with left length
0 through 8 and four right entries in \(0,2,4\). A second implementation uses
Nemenyi’s integer period theorem with a common block of length 256 and
enumerates the full nonbinary tree through length 128, discarding only
binary parents. All 72,267 finite-age words at positive lengths agree
individually with (1)–(2), their histograms and their total increments.
The physical enumeration checks the left wall index against the first
front bit 1. Exact sums by wall from the rotated enumeration check the
product, the two geometric formulas and every in-range shift through
distance 129, as well as the first out-of-range failure for each power
of two from 2 through 64.
Controls include the unreachable two-color prefix `002120`, the two
short witnesses of ages 2 and 4, and the October exact value
\(p_6(23)=26993564653/4503599627370496\). Rational bounds verify the
displayed digits of the limiting ratio.
