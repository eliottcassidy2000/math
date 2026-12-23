# A lower bound at the central integer by two-by-two minors

**PROVED identities, FINITE-EXACT bounds.** Use the
[rooted join](chan-pak-prime-port-matching.md#a-port-and-a-scale).
A port $(h,u)$ records the number of Hamilton paths and the number of
ordered two-path splits with the first possibly empty and the second
starting at the root. Appending a sink to the left board, taking the
converse on the right and reversing one root edge gives
$$
                         J=hb+2uv .
$$
The paths avoiding the reversed edge give $hb$. Those using it give
$2uv$, since the new sink can go in either left run. For requested $N$
and a left port with $h$ odd and $\gcd(h,u)=1$, set
$$
                 b_0=(N-2uv)/h,\qquad e=(b-b_0)/2 .
$$
Only integral $b_0$ enter the error histogram. At $e=0$ the joined
tournament has exactly $N$ paths. We count distinct port data, with
no identification of these counts with unmarked isomorphism classes.

The [paired central sieve](chan-pak-paired-central-sieve.md) gives
an unbounded family with large fibers for both targets. For a
prescribed prime the [seven comparison cuts](chan-pak-centered-comparison-rank.md)
give a conditional result, with finite tests on actual tournaments.
See also the [one-apex census through one hundred million](chan-pak-zero-fiber.md)
for a different set of restrictions on the two sides.

## 1. Which arrows reverse?

On positive integers the loop-free multiplication graph embeds in
the addition graph as the increasing edges $d\mid n$, $d<n$.
See [THM-362, natural operation graph shadows](../01-canon/theorems/THM-362-natural-operation-graph-shadows.md).
Reversing a selected divisibility edge $d\to n$ while retaining the
other edges gives the opposite orientation exactly on that pair.
For the inverse problem we need both arrow labels. At $N$ go back
along the sum to $(c,2d)$ and then back along the two product edges
to $(h,b)$ and $(u,v)$, retaining $hb=c$ and $uv=d$.
On the divisors of a fixed integer, $x\mapsto n/x$ reverses order.
Forgetting the cofactor loses the compatibility test at the next join.

Let $A(h,u)$ be the 0/1 incidence matrix of any finite set of available
ports. For $c+2d=N$, take unordered strict factor pairs $h<b$ of $c$
and $u<v$ of $d$. Allow a factor one. Put
$$
                 M=\begin{pmatrix}A(h,u)&A(h,v)\\
                                    A(b,u)&A(b,v)\end{pmatrix}.
$$
The number of **ordered** zero-error matches from this rectangle is
$$
               2\det(M)^2+4\prod_{i,j}M_{ij}.                 \tag{1}
$$
Indeed writing $x,y$ for the two diagonal products gives
$x+y=(x-y)^2+2xy$. The determinant detects exactly one successful
pairing. Both can succeed and cancel in the wedge. If just one factor
pair is tied, the contribution is twice the one diagonal product.
If both are tied it is the single product. Compare
[THM-2422, swap-fixed operation fibres](../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md).
Restrict to $h\le u<b\le v$. The other pairing now requires an
impossible port $b>u$, so every such witness contributes a unit square.
In particular the minor sum gives a lower bound **at the named
integer** before any averaging over nearby errors. Exterior products
kill linearly dependent vectors, which may even be distinct.

## 2. Both lanes from the same left tournament

Let the right ports be $(b,v)$ and $(B,V)$. For a primitive left
port with odd $h$ the exact simultaneous equations are equivalent to
$$
 hb+2uv=p,\qquad (B,V)=(7b-2ut,7v+ht),\quad t\in\mathbb Z .
                                                               \tag{2}
$$
Subtract seven times the first equation. The kernel generator
$(-2u,h)$ is primitive. Wedging the two right rows gives
$$
              bV-Bv=tp.
$$
For $t\ne0$, Cramer's rule recovers the left port as
$h=(V-7v)/t$, $u=(7b-B)/(2t)$. Conversely the determinant
condition and these formulas give both equations when the recovered
coordinates are admissible. At $t=0$ exact proportionality loses
the inverse and makes the second right port imprimitive at seven.
At $t=\pm1$, any common divisor within either right port divides $p$,
so the second right port is automatically primitive at seven for
$p\ne7$. If *both* right inputs are canonical strong one-apex
words, their second coordinates are odd. Equation (2) then requires
even $t$. The unit-step result below uses general rooted inputs.

For example at $p=1,000,003$, take
$$
           (h,u)=(415,456),\quad(b,v)=(445,894),
           \quad(B,V)=(2203,6673).
$$
Then $t=1$ and the two exact heights are $1,000,003$ and $7,000,021$.
The [independent checker](../04-computation/experiments/chan_pak_centered_comparison.py)
reconstructs the three boards and counts the paths of both joined
tournaments directly.

## 3. Finite lower bounds

All counts here use actual inputs. Filter each ordinary strong
tournament by $\gcd(H,K)=1$, where $K=P(2)$ is its ordered two-slot
count allowing empty slots. This suffices for $G=1$ since
$G\mid H$ and $G\mid K$. Require also $\gcd(h,u)=1$ at its root.
Deduplicating the singleton and all these rooted inputs on orders
three through nine gives **698,497** ports. The largest $u$ is
7,963. There is no claim of minimal order. We use three different
subsets of the zero fibre.

**Shared left.** In (2) take $v\le1400$ and $t\in\{-1,1\}$.
All three inputs belong to the library. Both outputs have at most
19 vertices. Count each left port once, even if both signs succeed.

| Prime range, inclusive | Primes | Minimum common left ports | A minimizer |
|---|---:|---:|---:|
| 227 to 2,000,000 | 148,885 | 1 | 227 |
| 10,000 to 2,000,000 | 147,704 | 11 | 10,163 |
| 24,945 to 2,000,000 | 146,177 | 35 | 26,759 |

The last missing prime below that full range is 223. Even without
primality the same test works for every odd first target from 11,177
to 1,999,999. For $227$ the data $(1,1),(73,77),(509,540)$ give
a unit step.

**One-apex right input.** Here the right port is precisely the
[canonical partner](chan-pak-prescribed-partner-density.md#2-working-backwards).
The contact word consists of the complemented low-first binary digits
of $v-1$. Take odd $3\le v\le1,400,001$ and apply both gcd tests
to this right board too. Count distinct $v$ at each target. The left
port is drawn from the library without an asymptotic slope restriction.

| Prime range through 2,000,000 | Minimum for $p$ | Minimum for $7p$ |
|---|---:|---:|
| starting at 3,463 | 1 | 6 |
| starting at 100,000 | 15 | 45 |
| starting at 1,000,000 | 60 | 57 |

In particular **every odd $N$ from 4,055 through 13,999,999** has
a zero in this family. The last missing odd height was 4,053.
These witnesses need not use the shared left port of (2). They
realize the same equation $e=0$, with no requirement to stay in
one preselected narrow sector of $b/v$.

**Strict wedges.** Use the full ordinary library on the right.
Thin the left to $u\le1730$ and at least one of $u\le260$,
$h\ge u-2$, $h\equiv1\bmod11$. This retains 16,546 left ports.
The modulus eleven is a computational sampling choice. For the
strict region $u<b$ in (1), the number of distinct successful
rectangles is

* at least two for every odd $233\le N<14,000,000$,
* at least $\lceil N^{1/3}\rceil$ for $N=p,7p$ for every prime
  $401\le p\le2,000,000$.

Each rectangle has exactly one order with $u<b$. Direct strong
tournament counts cover the odd integers 23 through 231, including
the exceptions to the strict rectangle test. This last check is
about the spectrum itself. It asserts no port restrictions there.

## 4. What survives an intact block

In the [intact version of the simultaneous growing-range sieve](chan-pak-conditioned-bridge.md#keeping-the-entire-left-block-intact)
one adds a source before a one-apex block $W$ and roots at the
source. Its port is $(H,K)$ with $H=H(W)$ and $K=P_W(2)$.
The exterior join touches the source and keeps $W$ homogeneous.
Any common prime of $H,K$ must divide the joined height. For a prime
target one needs $\gcd(H,K)=1$ since $H$ is smaller. For $7p$,
when $H<p$, this gcd can only divide seven. That is why excluding
the zero vector at both coordinates, rather than testing $G$ alone,
is the relevant local condition.

Take strong endpoint words on two through 21 chain sites, using the
same numeric cutoff $3\le v\le1,400,001$ as above **only to encode
the word**. Keep $\gcd(H,K)=1$ exactly and use the ordinary library
at the other end. The check needs only $v\le32767$. Indeed a word
with at least 16 bits has $K\ge2\cdot3^{14}$, so $2K>14,000,000$.
This test succeeds separately in both lanes for **110,540 of
148,925** primes from 23 through 2,000,000. Requiring the same
intact block for both would be a further restriction. There is
no inference of impossibility where this library misses.
The [height obstruction](chan-pak-intact-block-quotient.md)
explains the cost of keeping a bounded number of one-apex blocks
intact. The fixed finite right library here is also subject to a
direct counting bound since $K$ grows at least geometrically.

## Reproduction

From the repository root with nauty's gentourng available, run the
[bounded computation](../04-computation/experiments/chan_pak_centered_wedge.cpp).

    set -o pipefail
    clang++ -std=c++17 -O3 -DNDEBUG -fsanitize=signed-integer-overflow -fno-sanitize-recover=all 04-computation/experiments/chan_pak_centered_wedge.cpp -o /tmp/cp-wedge
    (for n in 3 4 5 6 7 8 9; do gentourng -q "$n"; done) | /tmp/cp-wedge

The subset recursion counts starts before summing the two-slot and
rooted counts. The one-apex pass uses the inversion recurrence at
one and two slots. All gates raise explicit errors, including the
7 and 21 hostile controls and the lower-bound tests. All thresholds
are finite. They provide no extrapolation to arbitrary primes.
