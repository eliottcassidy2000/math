# Exact Pollock differences with unrestricted digits of the lower count

**PROVED with FINITE-EXACT starting tables.** For each
\[
         E\in\{2,\ 674,\ 6974,\ 65564\},\qquad
         M=3^\alpha23^\beta61^\gamma\quad(\alpha,\beta,\gamma\ge0)
\]
and **every** residue \(z\bmod M\), there are arbitrarily large strong
tournament pairs differing only at the apex edge with
\[
               H_+-H_-=E,\qquad H_-\equiv z\pmod M.          \tag{1}
\]
These are joint statements about the ordinary lower count and exact
gain. In particular one can put the upper count at any requested
residue too, with the lower residue then determined. The three larger
gains are the corrections at \(3,10,31\) of the
[Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md).
The pure difference construction works on **all** rungs. This
simultaneous statement has been certified on the three indicated rungs.

## 1. Keeping the gain fixed while moving the common part

Use the [two-arm construction and notation](chan-pak-free-two-apex-exact-successors.md).
Let \(V\) be an outer word and \(l\ge1\) an adjustable zero-run length.

* For \(E=2\), take \(V=33W\), \(|W|\le5\), and
  \(P=Q=V0^l1,\ B=21\).
* For the other three gains let \(U\) be the corresponding tabulated
  word \(1033,1123213,11302021\). For a positive integer \(c\),
  let \(V\) have binary rows \(44c,149c\), padded to the length of
  the larger. Take \(P=V0^l U001,\ Q=V0^l U01,\ B=37\).
  In the expression \(44y-149x\) the new prefix contributes
  \(2^{l+|U|}(44\cdot149c-149\cdot44c)=0\).

This proves the exact gain in both cases. Both boards are strong.
For fixed prefix the lower count \(h(l)=H_-\) is \(\Theta(9^l)\).
Both apices can start the middle and final gaps at distinct wins in \(V\)
(the leading 1 in the second construction is a \(b\)-win and there
is a later \(a\)-win). Use the reflected losses to end the first and middle gaps.
Distribute the other sites of \(V\) in the first gap, the other
reflected sites in the final gap, and the fixed interior along a spanning path in the first
gap. Both runs of length \(l\) can be assigned freely to three gaps.
The upper bound counts all assignments and possible fixed internal orders.

## 2. Why six evaluations suffice

For a fixed apex order, store the first and middle gaps' last contact
bits, with an empty first gap treated as a loss and the empty middle
distinguished. Also store whether the final gap is occupied. At the
first use of the middle or final gap the preceding apex must win.
An empty middle at completion requires the apex edge in the chosen
order. This is the [three-gap recurrence](chan-pak-two-apex-terminal-responses.md)
with complementary last-bit convention.

On a repeated extreme letter, 0 or 3, the three individual gap
assignment operators commute, since each touches only its own gap,
and each is idempotent. On 0 an empty middle or final gap cannot
be started, giving the zero image for that choice. On 3 all starts
are allowed. Thus their sum is diagonalizable with eigenvalues in
\(\{0,1,2,3\}\). The two repeated runs are 0 on the left and 3 on
the reflected right. For \(l\ge1\), multiplication on the two sides
of the fixed interior gives
\[
          h(l)=\sum_{b\in\{1,2,3,4,6,9\}} A_b b^l.           \tag{2}
\]
This is the same spectrum as in the [extremal word calculation](chan-pak-two-apex-ternary.md).
The checker interpolates using \(l=1,\ldots,6\) over the rationals,
verifies the inverse, and checks that the reduced common denominator
is coprime to \(3\cdot23\cdot61\) for every prefix used. Thus the
following modular evaluations are well defined. It also cross-checks
the matrix evaluation on sampled prefixes by direct gap counting.

## 3. Starting tables

Set \(e=2\) for gain two and \(e=3\) for the other gains. For a given
prefix keep a residue only at the following successful starts, with
\(\nu_p\) denoting the usual divisibility exponent.

| Prime | Representative lengths \(l\) | Test | Recorded value |
|---|---|---|---|
| 3 | 6 through 11 | \(\nu_3(h(l+6)-h(l))=e\) | \(h(l)\bmod 3^e\) |
| 23 | 6 through 16 | \(\nu_{23}(h(l+11)-h(l))=1\) | \(h(l)\bmod23\) |
| 61 | 6 through 65 | \(\nu_{61}(h(l+60)-h(l))=1\) | \(h(l)\bmod61\) |

Use triples with the **same prefix** and with the 3 and 61 lengths
equal modulo six. There is no constraint on the 23 length, as
\(\gcd(11,60)=1\). Take the union over prefixes. For gain two use
increasing \(|W|\) and lexicographic order inside each length.
For the three corrections use \(c=1,2,\ldots\).

**FINITE-EXACT.** The table reports the first prefix count at which
every required triple is marked. Only arithmetic modulo \(3^{e+1}\),
\(23^2\), \(61^2\) is needed after interpolation.

| Gain | Prefixes tried | Distinct triples | Required |
|---:|---:|---:|---:|
| 2 | 580 | 12627 | \(9\cdot23\cdot61\) |
| 674 | 2449 | 37881 | \(27\cdot23\cdot61\) |
| 6974 | 2539 | 37881 | \(27\cdot23\cdot61\) |
| 65564 | 3985 | 37881 | \(27\cdot23\cdot61\) |

## 4. All higher digits

For \(p=23,61\) and corresponding \(d=11,60\), every base in (2)
satisfies \(b^d\equiv1\bmod p\). At a successful start \(r\) the
binomial theorem gives for \(l\equiv r\bmod d,\ l\ge1\)
\[
 h(l+ud p^j)-h(l)\equiv
      u p^j(h(r+d)-h(r))\pmod{p^{j+2}},\qquad j\ge0,\ u\ge0 .
\]
One more digit of the length parameter gives each next output digit
exactly once.

For 3 discard bases divisible by 3 and denote the remaining part by
\(f(2^l)\) with \(f(t)=A_1+A_2t+A_4t^2\). At the starting lengths
the discarded terms vanish modulo \(3^{e+1}\). Since \(2^6-1=63\)
has valuation two, the starting test implies
\(\nu_3(f'(2^r))=e-2\). Indeed the quadratic remainder vanishes
modulo \(3^4\), and \(e\le3\). The derivative has the same valuation
on the entire length class modulo six, since \(2^l\) is then fixed
modulo nine. For \(j\ge0\)
\[
 f(2^{l+6u3^j})-f(2^l)
 \equiv u3^j\cdot63\cdot2^l f'(2^l)\pmod{3^{j+e+1}} .
\]
To check the precision, the binomial remainder in
\((1+63)^{u3^j}\) is divisible by \(3^{j+4}\), using
\(\nu_3\binom{u3^j}{i}\ge j-\nu_3(i)\) for \(i\ge2\) in range.
The quadratic Taylor term is divisible by \(3^{2j+4}\).
Thus every next ternary digit is reachable, including when the
derivative itself has a factor of three.

Increase the requested precisions to at least \(e,1,1\) if needed.
For the desired residue select a successful starting triple. The lifts
give length classes modulo
\[
       6\cdot3^{\alpha-e},\qquad 11\cdot23^{\beta-1},
       \qquad 60\cdot61^{\gamma-1}.
\]
The only pairwise common factor is six between the first and last,
already matched. The Chinese remainder theorem allows an arbitrarily
large positive length in the joint class. Require \(l\ge\alpha\)
to restore the discarded terms at 3. This proves (1).

## 5. Two successive parent congruences

**PROVED.** Choose any starting integer \(z_3\) and either digit
\(\delta_a\in\{0,2\}\) independently at \(a=3,10\). Put
\(z_{3a+1}=9z_a+\delta_a\). Apply (1) separately at the three rungs.
Writing \(G_a=H_{+,a}\), this gives actual strong tournaments with
\(G_a-F(a)=H_{-,a}\) **exactly** and
\[
  G_{3a+1}-F(3a+1)\equiv 9(G_a-F(a))+\delta_a\pmod M .
\]
This is the numerical parent relation at both steps. The three choices
are independent. No identification of the output tournament with the
next input tournament follows.

**FINITE-EXACT.** For \(M=3^8 23^3 61^2=297038823327\) the following
compressed witnesses use digits \(2,0\). The first line separately
gives gain two at lower residue 61. Add any nonnegative multiple of the
displayed period to the length.

| \(E\) | \(H_-\bmod M\) | \(V\) | \(l\) | Period |
|---:|---:|---|---:|---:|
| 2 | 61 | 3331 | 7543114848 | 15525906660 |
| 674 | 23 | 1020033221330211 | 773262455 | 5175302220 |
| 6974 | 209 | 102120213222201 | 364753983 | 5175302220 |
| 65564 | 1881 | 10212122323121211 | 2312829306 | 5175302220 |

The checker constructs these lengths by digit lifting and verifies
both counts again by repeated squaring of the twelve-state path
transitions at the listed lengths and one period later. The second
calculation bypasses interpolation. The enormous lengths show why
precision without a useful size bound can be insufficient.

## 6. What survives absolute differences and square-sum tests

**PROVED.** Even for these ordinary counts, matching any finite
precision leaves the zero quotient undecided. On a progression from
(1), pass to sufficiently large lengths and then a subprogression
on which \(h(l)\) is constant modulo \(2^k\), for any fixed \(k\ge1\).
Indeed in (2) clear the denominator, wait for even bases to vanish
at the extra precision needed and use periodicity of the odd bases.
Take \(G\) equal to the first lower height on this subprogression.
The residuals \((h(l)-G)/M\) begin at zero and are unbounded while
all are divisible by \(2^k\).

For an integer row \(q\), define \((Dq)_i=|q_{i+1}-q_i|\).
Then
\[
          (D^j q)_i\bmod2
       = \bigoplus_{s\,\mathrm{bitwise\ subset\ of}\,j}
                    (q_{i+s}\bmod 2).
\]
Absolute difference reduces to addition modulo two. The binary
factorization of \((1+z)^j\) gives the Sierpiński support, equivalently
Rule 90 in staggered coordinates. Our quotient sequence has the same
entire parity triangle as the zero sequence. This diagnoses the loss
in a Gilbreath-style test and makes no assumption on prime gaps.

**CITED.** The [square-sum path classification](https://mathworld.wolfram.com/Square-SumProblem.html)
includes all odd sizes \(N\ge23\). Here \(N\) is the size of the
label set. On actual labels the edge \(h,h+2\) requires
\(2h+2=(2s)^2\), equivalently \(h=2s^2-1\). Neither 23 nor 61
passes as the lower label. Two consecutive such edges would give
two positive squares differing by one. See also the
[crossed sevenfold pairs](chan-pak-square-contact-23.md).

Finally, \(\log x/x\) increases up to \(e\) and decreases thereafter.
This gives \(e^\pi>\pi^e\) and \(3^4>4^3\). The relevant comparison
for coverage is the number of choices per unit of log height. A free
site has \(\log4/\log3>1\), while copying its reflection costs a
second site, yielding \(\log4/\log9<1\). Section 4 achieves arbitrary
finite digit agreement even on a much thinner set of heights.
The [sparsity theorem](chan-pak-free-two-apex-exact-successors.md)
rules out universal coverage by this particular edge edit.
**OPEN.** To obtain a prescribed parent \(G\) one still needs
\(H_-=G-E\) exactly. Chan–Pak remains open here.

**Reproduction.** The [checker](../04-computation/experiments/chan_pak_two_apex_pollock_staircase.py)
uses only Python integer and rational arithmetic.

    python3 -B 04-computation/experiments/chan_pak_two_apex_pollock_staircase.py
