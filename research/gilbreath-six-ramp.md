# Every prime wheel admits the 6,4,3,2 route with two long plateaux

**PROVED for local offsets.** The [single ramp](gilbreath_mersenne_two_unit_all_wheel_ramps_20261214.md)
through 4 can be continued for an arbitrarily long time at 3 before
reaching 2. Both durations can tend to infinity together, even with
every prime wheel imposed. Here wheel admissibility means that the
physical offsets omit a residue class modulo each prime. No primality,
consecutiveness or fixed starting prime is asserted.

Let \(k=5,17,29,\ldots\) run through \(5\bmod12\), \(P=2^k\), \(n=P+1\).
For **every** \(1\le m\le P\), take the following word of half-gaps:
\[
 6,\ 6,\quad (2+4j)_{0\le j\le n-2},\quad
 (4n-3+3t+{\bf1}_{t=m<P})_{0\le t\le m}.
\]
The unique larger-parent path of its apex, read from top to bottom, has
successive heights
\[
                 6,\quad 4^{[n]},\quad 3^{[m]},\quad 2,
\]
where brackets count repetitions. Thus its only positive sibling
payments are \(2,1,1\).

## Two pulses and an optional third

At row one the initial comparisons are 0 and 4, with the second 6
paying 2. The next fold pays zero against the first comparison.
Row two is
\[
              4,\quad 0^{[P-1]},\quad 1,\quad 0^{[m]}
\]
with the last zero changed to 1 if \(m<P\). The intervening zeros
keep the 4 unchanged. To track all remaining payments, omit the 4
and first leave the last bit unchanged. This binary string has a
single 1 at zero-based index \(P-1\). As each new bit from that pulse
onward is included, the corresponding sibling has height
\[
                   \binom{P-1+t}{P-1}\bmod2,\qquad 0\le t\le m.
\]
This is the adjacent XOR rule on binary data. By the submask formula
the payment equals 1 at \(t=0\) and \(t=P\), vanishing between.
If \(m<P\), changing the final bit flips just the last payment by the
extreme Pascal coefficient. The result is exactly the stated path.
In particular the last correction must be omitted at the first return
\(m=P\).

## Why the two quadratic images cannot cover a large prime

Summing twice the half-gaps, the physical offsets are 0, 12, then
\[
 Q(j)=24+4j^2\quad(0\le j<n),\qquad
 R(t)=3t^2+(8n-3)t+4n^2+22\quad(0\le t\le m),
\]
with the final \(R(m)\) increased by 2 if \(m<P\).
For a prime \(p\ge19\), complete the two quadratic images over
\(\mathbb F_p\). They have centers \(24\) and
\[
           c=4n^2+22-\frac{(8n-3)^2}{12},\qquad
           12(24-c)=(4n-6)^2-3.
\]
If the centers agree, 3 is a nonzero square modulo \(p\). The images
are then identical, since their leading coefficients are 4 and 3.
This prevents the case of complementary square classes at one center.

For distinct centers let \(\chi\) be the quadratic character. The
intersection has size at least
\[
 \frac14\sum_x(1+\chi(x-24))(1+\chi((x-c)/3))
            =\frac{p-\chi(3)}4\ge\frac{p-1}4.
\]
Each factor divided by two minorizes the image indicator, even at
the center. The cross sum without the factor \(\chi(3)\) equals
\(-1\) by substituting \((x-24)/(x-c)\) away from \(c\), which runs
over the field except 1. Hence in both cases the union, with the three
possible extra offsets \(0,12,R(m)+2\), has at most
\(p+4-(p-1)/4<p\) classes.

## The small primes

The offsets are even. For each remaining prime the table gives all
possible \(n\bmod p\) and an omitted class in the corresponding order.
It even allows the entire images of \(Q,R,R+2\) and both leading
offsets. The possible phases follow by running \(k\) through
\(5,17,\ldots,233\), since \(p-1\) divides 240 for every listed prime.

| \(p\) | \(n\bmod p\) | Omitted class |
|---|---|---|
| 3 | 0 | 2 |
| 5 | 3 | 1 |
| 7 | 5 | 2 |
| 11 | 0, 3, 7, 8, 9 | 10, 10, 4, 8, 4 |
| 13 | 7 | 5 |
| 17 | 3, 16 | 1, 4 |

**FINITE-EXACT.** Direct integer paths and complete wheels agree at
\(k=5\) for all 31 corrected endpoints. A separate check gives 2
at the uncorrected first return and 3 if that endpoint is mistakenly
corrected. The checker evaluates the eleven small-prime phases and
checks the image intersection on 4,169 prime and phase pairs with
\(19\le p\le199\).

    python3 04-computation/experiments/gilbreath_six_ramp.py
    python3 -O 04-computation/experiments/gilbreath_six_ramp.py

**Boundary.** These examples begin with 6 and have total depth
\(n+m+1\le2n\). The [anchored three-decrease theorem](gilbreath-three-decreases.md)
requires the entrance into 3 to be sublinear in the total depth of
any sufficiently late first failure. Thus the examples do not obey
that timing. They isolate what cannot be decided just from the two
long plateaux, their exact positive payments and all local wheels.
