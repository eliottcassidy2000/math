# A sparse Pascal mask at 1, with a sharp 22-digit case

**PROVED with a finite integer certificate.** For \(n\ge33\) let
\(k=2^n,\ P=2^k+1\). Use the [fixed counts](fermat-fixed-square-counts.md)
\[
 N_s=\#\{1\le y\le2^{k-1}: y^2\ne0,\ y^4=sy^2\bmod P\},
 \qquad s=1,27 .
\]
Let \(l\) be largest with \(2^l+l\le2n+4\) and put
\(b=n-l+1,\ m=2^{b-1}\). The previous test uses the bottom
\(b\) bits at both sites. **There is a fixed test of \(b-6\)
individual digits of \(N_1\) alone** if we can read as high as
position \(b+5\), counting from zero. This is within the
\(n+1\) digits in the fixed-count identity.

At \(n=33\) the exact list is
\[
            \boxed{0,\quad 2\text{ through }15,\quad
                      17,21,25,26,29,30,33 .}                    \tag{1}
\]
A prime has the pattern of 1. Every composite differs on this
list. These 22 digits are optimal in the formal population model
below, even with adaptive access to **both** sites. There is no
assumption that every formal population is realizable.

The price of reading fewer digits is six extra positions of
precision in the underlying count. The list does not evaluate
those digits. **OPEN.** Proving that the actual \(N_1\) differs
on the indicated positions at every \(n\ge33\) would settle the
remaining uniform question.

## A population follows the unhalved Collatz rule

Write \(r=\omega(P)\). With \(a_s\) the number of distinct prime
coordinates where \(s\) is a square, the
[local count](fermat-fixed-square-counts.md#the-lowest-set-bit-counts-active-coordinates)
gives, even with repeated factors,
\[
         N_s\equiv V_{a_s}\pmod{2^{n+1}},\qquad
         V_j=(3^j-1)/2,\quad V_0=0,\quad V_{j+1}=3V_j+1 .
\]
Thus \(N_1\) follows this recurrence in the **number of prime
coordinates**, with no claim that it is an integer Collatz orbit.
Dividing the next value by two gives the affine displacement rule.
At odd time \(r\), \(V_r\equiv1\bmod4\), and at even time it is
zero modulo four. In particular bit 1 carries no information.

For \(r>1\) odd, \(v_2(V_r-1)=1+v_2(r-1)\), by successive
squaring of 3 starting from \(3^2-1=8\). So testing bit 0 and
bits 2 through \(s\), for \(s\ge1\), imposes \(r=1+2^s t\).
On that progression the rest of the count is given by
\[
 W_s(t)=\frac{V_{1+2^st}-1}{2^{s+1}},\quad
 W_s(0)=0,\quad W_s(t+1)=A_s W_s(t)+C_s,\qquad
 A_s=3^{2^s},\quad C_s=\frac{3(A_s-1)}{2^{s+2}} .               \tag{2}
\]
The map from \(t\bmod2^w\) to \(W_s(t)\bmod2^w\) is bijective.
An advance by \(2^j\) toggles bit \(j\) and fixes all bits below
it, by the same valuation calculation. This gives an inverse
one bit at a time.

A short analytic version illustrates the effect. We have
\(C_2=15\) and \(C_{s+1}=C_s(1+A_s)/2\), so
\(W_s(t)\equiv-t\bmod8\) for \(s\ge2\). Take \(s=b-3\).
The size bound below leaves \(0\le t\le4\). Each positive
possibility turns on bit 2 of \(W_s(t)\), so testing position
\(b\) of \(N_1\) after the prefix suffices. This uses \(b-2\)
digits of the original count, including the parity test.

## The size bound and the two exceptional block lengths

**PROVED.** We have \(r<9m/8\). Indeed the \(i\)-th smallest
distinct prime is at least \(1+4ki\). If there are at least
\(R=9m/8\) primes, their product exceeds
\((4k R/\mathrm e)^R\). Since \(2n-l\ge2^l-4\), its binary
logarithm exceeds \((2^l-4)9m/8>k+1\) for \(l\ge6\).

Set \(d=b-27=n-l-26\). It starts at one. Normally set \(s=d\)
and \(w=32\), so \(t<9\cdot2^{23}\). There are two exceptions
in the bounds for the finite table.

| \(d\) | \(n\) | \(s\) | \(w\) | upper bound for \(t\) |
|---:|---:|---:|---:|---:|
|4|36|3|33|132,000,000|
|9|41|9|32|62,000,000|

These \(d\)'s occur only at the indicated \(n\), since \(l=6\)
through \(n=65\) and thereafter \(d\) never decreases. In each
row put \(R=2^s\) times the listed bound. Then
\(R\lfloor\log_2(4kR/3)\rfloor>k\), checked by integer arithmetic,
so the same product bound excludes \(r\ge R\).

## An all-width certificate with 31 rows

The [selector](../04-computation/experiments/fermat_sparse_fixed_digits.py)
stores eleven omitted positions as a binary mask \(U\) in each
row. Inspect bit 0 and bits \(2,\ldots,s\) of \(N_1\).
Then inspect bit \(s+1+j\) for every \(0\le j<w\) outside
\(U\). The total is \(s+w-11=b-6\).
Equivalently, take \(M\) whose set bits are exactly the inspected
positions. The combined Pascal parity is
\[
        \boxed{\quad\binom{M\mathbin{\mathrm{xor}}
                  (N_1\mathbin{\mathrm{xor}}1)}{M}
                 \equiv [P\text{ prime}]\pmod 2.\quad}             \tag{3}
\]
Indeed the lower index must be a binary submask of the upper one.
Each tested position must therefore have zero mismatch.
Equivalently one may use \(\binom{N_1-1+M}{M}\bmod2\) as in
the original test. If \(N_1\) is even, bit 0 creates a carry.
Otherwise subtracting one clears just that bit and any other
mismatch creates a carry.

To certify a row it suffices to find the first positive time at
which \(W_s(t)\bmod 2^w\) has support inside \(U\). The empty
submask first returns at \(2^w\). For each of the 2,047 nonempty
submasks the checker uses the bit inverse of (2), then checks the
result from the explicit formula. Each minimum exceeds the time
bound. At \(n=33\) it is 75,563,008, above 75,497,472.
The last row is permanent. For \(s\ge31\) one has
\(A_s=1\bmod2^{32}\), and the recurrence for \(C_s\) shows
\(C_{s+1}=C_s\bmod2^{32}\). Thus no later block needs testing.
This proves (3) because \(t=0\) means \(r=1\), and \(P\) is
[never a proper power](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).

The masks were found by treating the supports of the nonzero
differences as forbidden subsets of the positions one can skip.
Branch first on a digit occurring in many short forbidden subsets,
then test survivors by (2). Only the small positive certificate
is needed for (3).

## Why 22 is sharp in a specified model

At \(n=33\) give an observer individual digits below position 34
of the two words \((V_r,V_a)\). The target is \((V_1,V_0)\).
Permit all integral \(1\le r\le9m/8,\ 0\le a<r\).
This relaxes arithmetic constraints on the coordinate signs and
keeps the population bound. The true pair satisfies the conditions
because the Jacobi sign of 27 is negative.

**FINITE-EXACT.** Even just the formal competitors
\(2\le r<m,\ a=0\) force 22 reads on the target transcript.
The second word is identical throughout this family. For the
first word there are 33 potentially useful positions. The
[lower-bound checker](../04-computation/experiments/fermat_sparse_fixed_lower.cpp)
iterates the recurrence, keeping the 88,768 rows on which
\(V_r\mathbin{\mathrm{xor}}1\) has weight at most seven.
No twelve of the 33 positions can be omitted. For each row at
least one position in its support must be read. An empty remaining
support fails, a singleton forces a read, and otherwise the two
children read or skip a chosen digit. This exhaustive search has
151,523 nodes. The program also checks (1) directly throughout
the larger model. Since the reads on the target transcript must
distinguish every competitor, the lower bound covers adaptive
digit queries. It gives no lower bound for a different arithmetic
model or for whole-population operations.

**Where 27 matters.** Restrict instead to the original \(b\)
low positions at both sites, and impose the
[no-false-match restriction](fermat-fixed-square-counts.md).
A useful smaller formal model consists of the target, all
\(2\le r\le m,\ a=0\), and \(r=m+1,\ 1\le a<m\).
It needs exactly \(2(b-1)\) positions. In fact, as \(j\)
runs through a complete period modulo \(m\), \(V_j\bmod2^b\)
runs once through every word with bit 1 zero, by the order
of 3 modulo \(2^{b+1}\). The first family therefore permits
single mismatches at every useful bit of the first word, and
the second family does the same for the other word. This is a
statement about the information in the projected model. Additional
bounds on actual prime divisors can remove the second family.

**After the growing sieve.** The [stronger population bound](fermat-mask-at-one.md)
at \(n=33\) gives \(r<m\). In the model \(1\le r<m,\ 0\le a<r\)
the optimum below position 28 is now **26**, all at site 1.
The word \(V_0=0\) is the only missing word with bit 1 zero.
Every position from 2 through 27 can give a sole mismatch against
1 with \(a=0\). The test in the linked proof uses exactly those
positions. The lower bound of 22 below position 34 already uses
this reduced family.

## Reproduction

    python3 -B 04-computation/experiments/fermat_sparse_fixed_digits.py
    clang++ -O3 -std=c++17 04-computation/experiments/fermat_sparse_fixed_lower.cpp -o /tmp/sparse-lower
    /tmp/sparse-lower

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
d, mask, first positive match, bound 1 1719091200 75563008 75497472
d, mask, first positive match, bound 2 2468258048 77914112 75497472
d, mask, first positive match, bound 3 653723648 76546048 75497472
d, mask, first positive match, bound 4 4399767553 139714560 132000000
d, mask, first positive match, bound 5 653722624 76546048 75497472
d, mask, first positive match, bound 6 1651705120 77390048 75497472
d, mask, first positive match, bound 7 578750720 77020928 75497472
d, mask, first positive match, bound 8 645857408 77955968 75497472
d, mask, first positive match, bound 9 3056795682 74591982 62000000
d, mask, first positive match, bound 10 641663552 86626240 75497472
d, mask, first positive match, bound 11 653721728 76546048 75497472
d, mask, first positive match, bound 12 1714618704 90360000 75497472
d, mask, first positive match, bound 13 187794068 76365324 75497472
d, mask, first positive match, bound 14 1494974848 79495168 75497472
d, mask, first positive match, bound 15 1494843924 75549212 75497472
d, mask, first positive match, bound 16 1719074820 75563008 75497472
d, mask, first positive match, bound 17 2266726536 78118912 75497472
d, mask, first positive match, bound 18 645857312 85057760 75497472
d, mask, first positive match, bound 19 3056795657 75828999 75497472
d, mask, first positive match, bound 20 288981511 82856739 75497472
d, mask, first positive match, bound 21 252936608 91226112 75497472
d, mask, first positive match, bound 22 252936354 76554638 75497472
d, mask, first positive match, bound 23 252936608 91226112 75497472
d, mask, first positive match, bound 24 578748419 85798165 75497472
d, mask, first positive match, bound 25 118980772 91226112 75497472
d, mask, first positive match, bound 26 32735276 79246420 75497472
d, mask, first positive match, bound 27 566460536 80410680 75497472
d, mask, first positive match, bound 28 421233409 75534087 75497472
d, mask, first positive match, bound 29 566460536 80410680 75497472
d, mask, first positive match, bound 30 29589625 76449599 75497472
d, mask, first positive match, bound 31 578748425 75597631 75497472
F33 read 0 2 3 4 5 6 7 8 9 10 11 12 13 14 15 17 21 25 26 29 30 33
sparse digit tests passed at all 31 block shapes

3853ab7564552204df10ffdef22147dc07476cefc6bcdc104734b334c28965ed fermat_sparse_fixed_digits.py
6dfc2dd538ed80c84442ba4cee4cf86d7e0bd6048059bfb14cb1c5c091695ef9 stdout
```

</details>

<details>
<summary>Lower-bound output and SHA-256 checksums</summary>

```text
obstructions 88768, search nodes 151523, optimum 22

d780d1020de5a6f0516f14203df95dde77f484648ab558d36e94d92c29547c25 fermat_sparse_fixed_lower.cpp
e96dbf809a5335cf972e6e3ab47ee1a4f090a70a040938c0de4ca9199e7c9316 stdout
```

</details>
