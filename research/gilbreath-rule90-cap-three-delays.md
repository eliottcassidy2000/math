# When can an appended 3 first spoil a binary wall?

**PROVED.** For an arbitrary good prefix of length \(L\) with entries
from 0 through 3, appending 3 and then zeros gives either no failure or
a first failure of age at most \(Q-2\), where \(Q\) is the smallest
power of two **strictly greater** than \(L\). Every age in this interval
occurs. If the last prefix entry is 1 or 2, exactly one prefix parity
pattern is possible per finite age. Earlier 3s are allowed.

With freedom to choose the continuation, the shortest attack has a
different exact formula. Even **without a cap on the prefix**, at most
\(L\) appended terms from a suitable two-letter alphabet suffice.
These are statements about continuations. They do not assert that the
chosen terms can be consecutive prime half-gaps.

## Setup and the inherited test

Let \(D\) be adjacent absolute difference. A word \(x_0,\ldots,x_{L-1}\)
is good when its wall \((D^t x)_0\), for \(0\le t<L\), lies in
\(\{0,1\}\). This is the normalized problem. In a row starting with
1 followed by \(2x_i\), the first wall value above 1 in the normalized
problem breaks the leading 1 one step later. Starting from the prime
row, the first difference has this form with \(x_i\) the successive
half-gaps from prime 3 onward.

At any cap, wall parity is a sheared Rule 90 read
\[
 p(t)=\bigoplus_{i\subseteq t}(x_i\bmod 2),
\]
where inclusion means bitwise inclusion. The new symbol \(x_t\)
has coefficient one. At cap three call a top position marked if its
entry is 1 or 2. A good nonzero word starts with zeros followed by 1.
After that first 1, a prefix ending at \(t\) stays good precisely when,
at each new site, the trailing run of wall parity zeros has length at
most the index of the last mark so far. This is the
[interval criterion](gilbreath-cap-three-wall-fibres-record-zero-runs.md)
in online form. A run of current length \(i\) ending at \(t\)
requires a mark in \([i,t]\).

For a direct proof, let the last parity one be at \(s=t-i\). In
\(D^s x\) the first \(i+1\) cells are all odd by Pascal inversion.
For the prescribed binary wall they must all equal 1. Indeed, the first
departure from a constant row sends its absolute difference from that
constant straight to the wall at the corresponding offset. Each odd
cell here is 1 exactly when its length-\((s+1)\) top interval contains
a mark. A 3 requires an entirely extreme footprint by
[maximum rigidity](gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md),
and an all-extreme footprint stays in \(\{0,3\}\). At the new position
this tests \([i,t]\). A parity one at \(t\) itself is 1 because its
whole prefix contains the initial mark. Thus the first violation after
a good nonzero prefix is exactly a 2.

## One prescribed 3 and a zero tail

Fix a nonzero good prefix and let \(j\) be its last marked index, with
indices starting at zero. Append \(x_L=3\) followed by zeros. In this case
\[
 p(t)=\binom tL+\sum_{i<L}(x_i\bmod2)\binom ti\pmod 2.
\]
This is \(Q\)-periodic by the binary submask rule. The last mark never
moves. The failure age is therefore
\[
 \tau=\min\{t-L : t\ge L,\ p(t-j)=\cdots=p(t)=0\},
 \qquad \min\varnothing=\infty .
\]
The test at \(t=L-1\) passes by goodness, so its periodic copy at
\(L+Q-1\) passes too. The search ends at \(L+Q-2\). For an all-zero
prefix, the first appended 3 fails at age zero directly.

If the 3 is instead followed by \(R\) zeros and then a 1 or 2 and any
tail over \(\{0,1,2\}\), failure occurs exactly for finite
\(\tau\le R\). Once a new mark arrives at index \(h\), it protects that
step. Could a later zero run outrun this mark? When zeros alone follow
the latest mark, through any given time, the parity is a nonzero
binomial polynomial of degree at most \(h\). Such a sequence cannot
have \(h+1\) consecutive zeros, since its first \(h+1\) values after
any translation recover every coefficient. The initial 1 ensures
nonvanishing. Repeat at each further mark. This explains the role of
the tail condition in the
[single size-six law](gilbreath-rule90-size-six-all-age-distribution.md).
For instance \(x=(1,2)\) gives age 1, impossible in that binary-prefix
law, and \(x=(1,1,2)\) gives infinite age.

## A complete list when the last site is marked

Suppose \(j=L-1\). For each \(0\le u\le Q-2\), set \(v=Q-1-u\).
Then
\[
 \boxed{\quad \tau=u\quad\Longleftrightarrow\quad
 x_i\equiv\binom{v}{L-i}\pmod2\quad(0\le i<L).\quad}
\]

Indeed failure at age \(u\) requires zeros at \(u+1,\ldots,u+L\).
In a binomial expansion for \(p(u+1+t)\), those values determine all
coefficients through degree \(L-1\) to be zero, by triangularity.
The degree-\(L\) coefficient stays 1 under translation by Vandermonde.
Thus \(p(t)=\binom{t+v}L\bmod 2\) by periodicity. Expanding once more
gives the displayed bits. Conversely this pattern has precisely the
specified block of \(L\) zeros, preceded and followed by ones
(\(\binom{Q-1}L\) and \(\binom{Q+L}L\) are odd). There is no longer
zero block by triangularity. Two distinct such blocks in a period would
require at least \(2L+2>Q\) sites, so the first admissible end time is
\(u+L\), as claimed.

At least one prescribed prefix bit is 1. In fact the submask \(2^{\nu_2(v)}\)
of \(v\) lies between 1 and \(Q/2\le L\). Use 0 before the first odd
site, then use 1 for each odd bit and 2 for each even bit. This lift is
good and ends in a mark. In particular \(u=Q-2\) is attained by
\(0^{L-1}1\). No probabilistic interpretation for primes is needed.

More generally put \(b=L-1-j\). At any prescribed finite age there are
at most \(2^{\max(0,b-1)}\) possible parity words for this \(j\).
In the expansion starting at the first of the \(j+1\) final zeros,
only coefficients at degrees \(j+1,\ldots,L\) are free, with the last
fixed to 1. The preceding bit must be 1 by first failure and previous
goodness. Evaluation one step back sums all coefficients modulo two
(use the argument \(Q-1\)). This is one independent constraint if
\(b>0\). Some candidate words may violate an earlier test.

## Shortest chosen continuation and the uncapped obstruction

Let \(r\) be the number of trailing zeros in the old binary wall, and
\(s=L-1-r\) the last 1. For a nonzero good cap-three prefix the shortest
continuation over \(\{0,1,2,3\}\) that causes failure has length
\[
                         k=j+1-r\in[1,L].
\]
There is **exactly one** such word of length \(k\). Indeed the zero run
can increase by at most one each step and the last mark can only move
right. Equality requires no new marks and all new parity reads zero.
The letters 0 and 3 realize precisely this prescription, uniquely, by
triangularity. The example \(0^{L-1}1\) requires \(L\) new symbols.
For an all-zero prefix, appending 2 or 3 fails immediately.

Now drop the height cap on the good prefix. For **any** nonnegative
integer \(a\) and odd integer \(C\ge3\), a word over
\(\{a,a+C\}\) forces failure within \(s+1\le L\) new positions.
This improves the [earlier adversarial bound](gilbreath_cap_three_adversarial_prefix_control_20261214.md)
for good prefixes. If the old wall is entirely zero the prefix is zero
and one large letter suffices. If \(s=0\) the prefix is constant 1 and
the same choice works. For \(s\ge1\), prescribe the next \(s+1\) wall
parities to be zero. There is a unique choice of the new letters.
If the wall stayed binary it would have a 1 at \(s\) and then zeros
through \(L+s\). The first \(L+1\) entries in row \(s\) would all
equal 1, by the constant-row argument. Yet its cell at position \(L\)
uses only new letters. After one difference those letters give
\(\{0,C\}\), an invariant alphabet excluding 1. This proves the bound
and the cap-three example proves sharpness for \(a=0,C=3\).

Taking \(a=C\) with \(C\) a multiple of any fixed odd wheel modulus
keeps every new physical increment \(2a\) or \(2(a+C)\) zero modulo
that modulus. Thus even a requirement to avoid divisibility by those
primes cannot, on its own, guarantee arbitrary continuations from a
coprime endpoint. This does not preserve primality or the absence of
intervening primes. The actual-prime
[odd-entry bounds](gilbreath-rule90-sparse-endpoint-spacing.md)
leave precisely an integer and location problem. Long parity-zero runs
cannot simply be ruled out by assuming an arbitrary bounded future.

## Finite replay

Run the [checker](../04-computation/experiments/gilbreath_rule90_cap_three.py)
with and without Python optimization.

    python3 04-computation/experiments/gilbreath_rule90_cap_three.py
    python3 -O 04-computation/experiments/gilbreath_rule90_cap_three.py

**FINITE-EXACT.** Of 87,380 cap-three prefixes at lengths 1 through 8,
18,282 are good, including eight zero words. The direct integer strip
iterated through a failure or a repeated state gives 1,729 finite ages
and 16,545 infinite ages among the nonzero good words. All 50 prescribed
lifts agree. Direct evaluation also checks 73,629 ternary tails of length
five after the 3 for all good prefixes through length five. Exhaustive
continuation search through prefix length five
tests 85,072 words at the predicted shortest lengths. The uncapped
construction passes 13,520 tests on nonzero good prefixes through length
six with entries from 0 through 6 and four pairs of continuation letters.
A hostile larger-cap control is \(1,2,3,4,1\), with wall \(1,1,0,0,2\).
Here even appending a mark to a good prefix can fail.
