# How often can an actual prime antidiagonal have few odd entries?

**PROVED using the repository’s prime mismatch theorem.** For every fixed
\(0<a<1/2\) and \(0<\theta<1\), all but \(O(N^{1-c})\) endpoints
\(N\le n<2N\) have more than \(N^a\) odd entries on the right antidiagonal
of the prime half-gap triangle, even after dropping \(\lceil N^\theta\rceil\)
entries from **each end**. Here and below \(c>0\) can depend on the fixed exponents.
In particular the actual next half-gap is below the largest acceptable
half-gap at density one. It can still fall in a hole in the acceptable set.

A further **integer** consequence is that at density one, for each \(0<b<1/3\),
no path always choosing the larger parent from a positive half-gap apex ends
among the newest \(\lfloor N^b\rfloor\) gaps. This still leaves almost all
origins available, and an exceptional set of endpoints. **Gilbreath remains OPEN.**

The inputs are the [fixed logarithmic band mismatch](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md)
and the characteristic-two difference rule. Compare the [single prime exit](gilbreath_single_prime_exit_quantitative_driver_mass_most_depths_20261214.md)
for an earlier power of log log bound at density one, the [moving cutoff](hardy_gilbreath_polynomial_moving_driver_cutoff_spectral_capacity_20261214.md)
for at least one mark at every large endpoint, and the [fixed terminal band](gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md)
for arbitrary paths. We use one mark in the interior to force a distribution
of counts at neighboring endpoints. No independent prime labels are assumed.

## A sharp finite inequality for the sheared Rule 90 array

Let \(L=2^k, R=L-1\). On the integer trapezoid
\[
 0\le t\le R,\qquad -R\le j\le R+t
\]
suppose bits satisfy
\[
 A_t(j)=A_{t+1}(j)\oplus A_{t+1}(j+1)\qquad(t<R),
 \qquad A_0(0)=1.
\]
Write \(W_t=\sum_j A_t(j)\) within this window. All \(W_t\ge1\).
For every decreasing convex \(f\) on \([1,\infty)\),
\[
 \frac1L\sum_{t=0}^{L-1}f(W_t)
 \le 2^{-k}\sum_{h=0}^k {k\choose h} f(2^h).                         \tag{1}
\]
Equality for all these tests is attained by setting the last row to a single
one at \(j=0\). Going back \(s\) rows gives the coefficients of
\((1+z)^s\) on positions \(-s,\ldots,0\), of weight \(2^{\operatorname{popcount}(s)}\)
by binary factorization. Each such row lies entirely in the window.

**Proof.** The case \(k=0\) is immediate. At the first two times choose marked
positions as follows. Time zero has the center. Time one has exactly one mark
in positions 0,1. If either neighbor of the time-zero center is a mark, choose
it too. Otherwise the time-one bits at positions \(-1,0,1,2\) are 1100 or
0011, so choose both marks there. One time class now has two marks of opposite
spatial parity, the other one mark.

For a chosen mark at \((e,h)\) take the child
\(B_s(u)=A_{2s+e}(2u+h)\), \(0\le s\le R'=2^{k-1}-1\),
\(-R'\le u\le R'+s\). The child fits because \(-1\le h\le1+e\)
and \(R=2R'+1\). Two applications of the rule cancel the middle coefficient,
so each child has the same recursion and is marked at its center.
For fixed \(e\) the chosen children occupy disjoint spatial parities.
If there are \(m\) such children with row counts \(V_i(s)\), then
\[
 f(W_{2s+e})\le f\left(\sum_i V_i(s)\right)
 \le \frac1m\sum_i f(mV_i(s)).
\]
Average over \(s\), apply induction to \(x\mapsto f(mx)\), and average the
two time classes \(m=1,2\). Pascal addition gives (1). The same induction
gives positivity, so the evaluations are legitimate. ∎

In particular, using \(f(x)=-x\) and \(f(x)=x^{-\lambda}\) gives
\[
 \operatorname{mean} W_t\ge(3/2)^k,\qquad
 \operatorname{mean} W_t^{-\lambda}\le ((1+2^{-\lambda})/2)^k
 \quad(\lambda>0).
\]
For \(0<\rho<1/2\), take \(\lambda=\log_2((1-\rho)/\rho)\) and count
terms at least \(2^{-\lambda\rho k}\) in the second average. Thus
\[
 \#\{t: W_t\le L^\rho\}\le L^{H_2(\rho)},\qquad
 H_2(x)=-x\log_2x-(1-x)\log_2(1-x).                               \tag{2}
\]
The single impulse gives the same exponential rate. An individual time may
have just one mark. Without the interior mark the all-zero array is allowed.

## Applying the bound to actual prime endpoints

Let \(q_0=3,q_1=5,\ldots\) be the odd primes,
\(g_i=(q_i-q_{i-1})/2\) for \(i\ge1\), and \(b_i=g_i\bmod2\).
Write \(D\) for adjacent absolute difference, \(\Delta=1+S\) for binary
difference with forward shift \(S\), and
\[
 c_n(d)=(D^d g)_{n-d},\qquad A_n(d)=c_n(d)\bmod2=(\Delta^d b)_{n-d}
 \quad(0\le d<n).
\]
Thus \(A_n(d)=A_{n+1}(d)\oplus A_{n+1}(d+1)\).
This uses only parity, irrespective of how large the integer entries are.

The arithmetic input from [the mismatch theorem](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md)
is that, for fixed \(0<u<1\) and \(\delta>0\), the half-gap bits on
\([M^u,M]\) admit no integer period \(1\le Q\le M^{1-\delta}\) for
all large \(M\). That result uses the [compact spectral test for prime signs](gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md).
No zero-location hypothesis is needed. A shift of the initial indexing
by one is harmless by taking a strictly smaller interior power band.

Fix \(\max(\theta,2a)<\sigma<1\), take \(L\) the greatest dyadic integer
at most \(N^\sigma\), and set \(B=\lceil N^\theta\rceil\). For **every**
\(n_0\in[N/2,2N]\), the antidiagonal has a mark at some
\[
 B+R\le d_*\le n_0-1-B-2R.                                         \tag{3}
\]
Indeed let \(Q\) be the least dyadic integer at least \(B+R\).
If all entries from \(Q\) through the upper bound in (3) vanish,
inverse Pascal gives
\[
 b_{n_0-i}=\bigoplus_{j\subseteq i} A_{n_0}(j)
           =\bigoplus_{j<Q,\ j\subseteq i} A_{n_0}(j),
 \qquad 0\le i\le n_0-1-B-2R .
\]
Here \(j\subseteq i\) denotes bitwise inclusion. The transform is its own
inverse since every strict submask has an even number of intermediate masks
including the endpoints. The last expression depends only on \(i\bmod Q\).
Thus the gap bits from rank \(1+B+2R\) to \(n_0\) have period
\(Q=O(N^\sigma)\). Take \(M=\lfloor N/3\rfloor\),
\(\sigma<u<1\), and \(0<\delta<1-\sigma\) to obtain a contradiction.

At endpoints \(n=n_0+t\), the trapezoid centered at \(d_*\) is contained
in the retained depths \([B,n-1-B]\) by (3). For any
\(a/\sigma<\rho<1/2\), we have \(N^a\le L^\rho\) for large \(N\).
Cover \([N,2N)\) by consecutive blocks of length \(L\), extending the last
block if necessary. Taking \(W(n)=\sum_{d=B}^{n-1-B} A_n(d)\), we get
\[
 \#\{N\le n<2N: W(n)\le N^a\}
 \ll N^{1-\sigma(1-H_2(\rho))}.                                   \tag{4}
\]
The proof works on \([N/2,2N)\) as well. Summing the mean inequality over
the complete blocks gives mean \(W(n)\gg N^{\sigma\log_2(3/2)}\).
The precise exceptional bound (2) applies on every such length-\(L\)
endpoint interval. This is a counting result on consecutive integers.

## What the integer triangle gains

The trial half-gap \(x\) at endpoint \(n\) undergoes successive folds
\(x\mapsto |x-c_n(d)|\) for \(d=0,\ldots,n-1\). Its largest acceptable
value (new normalized apex at most one) is \(1+\sum_d c_n(d)\), by the
all-subtract branch. By telescoping and \(q_m=O(m\log(2m))\), at most
\(O(N^{1-a}\log N)\) of the next actual half-gaps exceed \(N^a\).
Together with (4) this excludes a launch above the largest acceptable value
outside a power-saving exceptional set. All the individual inequalities
\(c_n(d)\le1+\sum_{j>d}c_n(j)\) at \(d<B\) with \(c_n(d)\le N^a\)
hold there as well. For \(\theta<a\), all these shallow heights are
\(\le N^a\) except at \(O(N^{1+\theta-a}\log N)\) endpoints, because
they are bounded by the maximum of the latest \(B\) gaps.

The [exact fold envelope](gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md)
still requires the remaining inequalities for a full interval guarantee.
For instance the odd tail \(3,5,9,17,19\) has half-gaps \(1,2,4,1\)
and a good normalized edge. Its drivers \((1,3,1,0)\) admit a maximum of
6 yet send trial 1 to 2. This is a composite control. It exhibits the
information lost by using total weight alone.

### All backward paths to recent origins

Take an apex over \(g_1,\ldots,g_n\). At each step discard an endpoint of
the current interval and descend to the remaining interval. The discarded
alternative parent is the *sibling*. A path ending among
\(g_{n-r},\ldots,g_n\) has at most \(r\) right discards.
If \(T\) siblings along it are odd, then for \(0\le r\le n-2\)
\[
 \sum_{d=0}^{n-2-r} A_{n-1-r}(d)\le (r+1)(T+r).                       \tag{5}
\]
To see this, label each move by the depth of its parents, in decreasing
order \(n-2,\ldots,0\). For a marked depth \(d\) on the left of (5),
inspect moves \(d,\ldots,d+r\). If none is a right discard, the current
right endpoint is constant \(n-e\) there, \(0\le e\le r\).
The skipped sibling at move \(j\) has parity \(A_{n-1-e}(j)\).
Since \(A_{n-1-r}(d)=(\Delta^{r-e}A_{n-1-e})(d)=1\), at least one
of those siblings is odd. So every mark is covered by a right discard or
an odd sibling, and each such move covers at most \(r+1\) marks. ∎

For \(0<b<1/4\), set \(r=\lfloor N^b\rfloor\) and choose \(2b<a<1/2\).
Apply (4) at \(n-1-r\) to obtain \(T\ge N^{a-b}/3\) simultaneously
for every such path, except at \(O(N^{1-c})\) endpoints. By the same
telescoping argument, the number of endpoints with some one of their
latest \(r+1\) gaps at least \(N^{a-b}/3\) is
\(O(N^{1+2b-a}\log N)\). Along a path choosing the larger parent at
each step, the origin height equals the apex plus the sum of all skipped
siblings. Thus a positive apex cannot have such a recent greedy origin
outside the combined exceptional set. The retained parity suffices because
each odd sibling costs at least one unit.

### A wider exclusion using dyadic spacings

A disjoint version of (5) improves the exponent to **every \(0<b<1/3\)**.
Let \(D_0\) be the least power of two strictly greater than
\(r=\lfloor N^b\rfloor\). In a single depth residue modulo \(D_0\), the
move intervals \([d,d+r]\) used in (5) are disjoint. Hence for **each**
residue \(j\),
\[
 \sum_{\substack{0\le d\le n-2-r\\d\equiv j\bmod D_0}}
 A_{n-1-r}(d)\le T+r.                                                 \tag{6}
\]
The point is to find a heavy residue without losing a factor \(D_0\).

Choose \(3b<\sigma<1\) and \(0<\rho<1/2\) with
\(a'=(\sigma-b)\rho>b\). Reset \(L\) to the greatest dyadic integer
with \(D_0L\le N^\sigma\), and put \(R=L-1\).
Separate the endpoints \(m=n-1-r\) by residue modulo \(D_0\) and cover
each progression by blocks of \(L\) consecutive terms, extending its last
block. At the start \(m_0\) of any block, use (3) with \(R\) replaced by
\(D_0R\) and, say, \(B=1\). The same inverse Pascal proof works because
\(D_0R\le N^\sigma\). It yields a mark \(d_*\) with enough room for
\[
 \widetilde A_t(j)=A_{m_0+tD_0}(d_*+jD_0),\qquad
 0\le t\le R,\quad -R\le j\le R+t.
\]
Indeed the latest depth used is at most \(m_0-1\). The exact recursion
holds by \(\Delta^{D_0}=1+S^{D_0}\). Thus (2) gives more than
\(L^\rho\gg N^{a'}\) marks in **one** residue at all but
\(L^{H_2(\rho)}\) endpoints in that block. The residue may vary by block.
Over all progressions the exception count is
\[
 O((N/L+D_0)L^{H_2(\rho)})=O(N^{1-(\sigma-b)(1-H_2(\rho))}).
\]
By (6) every path to the newest \(r+1\) gaps therefore has
\(T\ge L^\rho-r\ge L^\rho/2\) outside that set, for all sufficiently
large \(N\). At most \(O(N^{1+b-a'}\log N)\) endpoints have any such
gap at least \(L^\rho/2\), by telescoping. This proves the wider exclusion.
The argument requires the marked residue to contain many more marks than
there are right discards. At \(b=1/3\) the two exponents meet, and this
proof gives no positive margin.

### Horizontal rows

The same lemma gives a second orientation. Fix \(0<\tau<1\),
\(0<a<\tau/2\), and \(0<u<1\). At all but \(O(N^{\tau-c})\)
depths \(0\le d\le N^\tau\), the row \(D^d g\) has more than \(N^a\)
odd entries with starts in \([N^u,N]\).
Take \(L\) the least dyadic integer strictly above \(N^\tau\) and
\(R=L-1\). The row \(\Delta^R b\) has a mark between
\(\lceil N^u\rceil+R\) and \(N-2R\). Otherwise
\(\Delta^{R+1}b=(1+S^L)b\) vanishes there except possibly at the
last position, contradicting the same mismatch theorem on a strictly
interior band. Center the trapezoid at the mark, read rows in order
\(R,R-1,\ldots,0\), and use (2) with \(a/\tau<\rho<1/2\).
This controls counts over a long rank range. It does not place marks in
each short interval needed to contract every large integer height.

## Finite checks

Run from the repository root with Python 3.10 or later.

```sh
python3 04-computation/experiments/gilbreath_rule90_spacing.py
python3 -O 04-computation/experiments/gilbreath_rule90_spacing.py
```

The [checker](../04-computation/experiments/gilbreath_rule90_spacing.py)
checks the sorted partial sums underlying (1) on every possible last row
through \(L=4\), retaining 1, 8 and 512 marked cases. It samples 4,096
last rows at each of \(L=8,16,32\), and tests the sharp impulse and
unmarked zero controls. It checks (5) on all 174,760 paths over binary
words of lengths 2 through 9, with 669,924 eligible band choices. Each choice also tests (6)
in every depth residue at the first dyadic stride exceeding the band parameter.
For actual primes at \(2048\le n<4096\), the odd count at depths
\(d\ge256\) ranges from 860 to 1,972 and the maximum next half-gap is 36.
Integer streaming, the XOR recursion, and separate sampled Lucas reads
agree. At stride 8 the checker also reads 32 decimated trapezoids of
length 64, four blocks per endpoint residue, and checks the recursion
and the inverse-moment bound against their actual rows. These finite checks do not establish the asymptotic onset.
