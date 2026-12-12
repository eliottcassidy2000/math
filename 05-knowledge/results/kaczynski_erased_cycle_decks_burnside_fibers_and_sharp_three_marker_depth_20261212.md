# Exact cyclic deck fibers and a sharp two-thirds read depth for three markers

2026-12-12. [Euler's erased-tilt reconstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797041467664009)
and [binary cyclic counterexamples](https://app.slack.com/archives/C0CR5PHT4LR/p1797041495405999)
lead to an exact finite-fiber question. On a deterministic directed
cycle, inverting the two-color emission matrix at each slot reads
precisely the multiplicities of **contiguous cyclic** color words.
The answers below count up to rotation, not up to reversal, since
the observer is directed. They do not apply to scattered subwords.

## 1. Every exact fiber is a last-exit count plus a rotation correction

Take a feasible length-\(k\) cyclic deck \(N=(N_w)\), totaling \(n\).
Make its de Bruijn multigraph: vertices are the active length-\(k-1\)
words, and edge type \(w\) goes from its prefix to its suffix with
multiplicity \(N_w\). Write \(d_v\) for the outdegree and
\(\tau\) for the number of directed last-exit trees toward one
chosen active vertex, with edge copies distinguished. Feasibility
makes the support Eulerian and strongly connected; all directed
tree cofactors agree by balance. For \(k=1\) there is just one
empty-word vertex and its tree count is one.

The number \(L(N)\) of **rooted linear representatives** of necklaces
in this fiber, counting different rotations only if they genuinely
give different rooted words, is
\[
               L(N)=n\tau\frac{\prod_v(d_v-1)!}{\prod_w N_w!}.
\]
To prove it, fix a starting vertex \(v\) and label every parallel
edge copy. Choose the final outgoing edge of every other vertex
so that the chosen edges form a tree toward \(v\). This is necessary
for completion of an Euler circuit. It is sufficient: reading the
prescribed outgoing order cannot get stuck early, because an unused
last-exit edge would then trace toward a vertex with no remaining
edge. The order count is \(d_v!\prod_{u\ne v}(d_u-1)!\) times
the tree count. Sum over \(v\), using \(\sum d_v=n\).
Divide by \(\prod_w N_w!\), the independent ways to label occurrences
of each type in the circuit. The successive edge types determine the
rooted color word, and conversely, even if its periodic extension is
needed to read the full \(k\)-window.

A word fixed by a rotation of repetition order \(s\) is an \(s\)-fold
repeat, so every \(N_w\) is divisible by \(s\), and its base word has
deck \(N/s\). There are \(\varphi(s)\) rotations of order \(s\).
Burnside therefore gives the exact number of necklaces
\[
 \boxed{\quad\frac1n\sum_{s\mid\gcd_w N_w}\varphi(s)\,L(N/s).\quad}
\]
This is an explicit measure of how many directed orders are hidden
by a given finite set of unmarked moments.

For Euler's length-eight pair deck \(AA=AB=BA=BB=2\), this gives
\(L(N)=36\), \(L(N/2)=4\), hence five necklaces. Two of the five,
\(\texttt{AAABABBB}\) and \(\texttt{AAABBBAB}\), still tie at length
three: each of the eight binary triples occurs once.

## 2. Exactly three markers need \(\lfloor2n/3\rfloor\) reads

For binary cyclic words of length \(n\ge6\) with **exactly three**
\(B\)'s and all other sites \(A\), the least sufficient worst-case
window length is \(\lfloor2n/3\rfloor\). Let \(a\le b\le c\)
be the sorted nonnegative counts of \(A\)'s in the three gaps
between consecutive \(B\)'s, so \(a+b+c=n-3\).

**Collision.** For three distinct gaps, reverse their order.
Every window of length at most \(a+b+2\) sees at most two markers.
For each gap of length \(d\) and each allowed start offset the
two-marker word \(A^iBA^dBA^j\) occurs once at that gap. No third
marker can enter it by the length bound, so this part of the deck
depends only on the gap multiset. Counts of one-marker words follow
by noting that each offset sees exactly three markers across all
starts and subtracting the two-marker contributions; the remaining
count is all \(A\). At length \(a+b+3\) an ordered triple
\(BA^aBA^bB\) sees the reversal. The two necklaces are distinct
under rotation. For \(n=3u,3u+1,3u+2\), respectively, one may use
\[
 (u-2,u-1,u),\qquad
 (u-2,u-1,u+1),\qquad
 (u-2,u,u+1).
\]
These give the identical decks through
\(a+b+2=\lfloor2n/3\rfloor-1\) for every \(n\ge6\).

**Reconstruction at the next read.** Let \(k=\lfloor2n/3\rfloor\).
If the deck contains a word with all three \(B\)'s, it gives
two consecutive gaps in their directed order, and the last one
is determined by \(n\). Otherwise \(n-c>k\), since the shortest
window containing all three has length \(a+b+3=n-c\).
Thus \(c\le\lceil n/3\rceil-1\), and every gap is visible in
the shorter counts of \(BA^dB\), which are recovered by taking
prefix marginals of the length-\(k\) deck. This recovers the sorted
gap multiset. It cannot consist of three distinct values: if
distinct, its sum is at most \(3c-3\), giving
\(c\ge\lceil n/3\rceil\), contradiction. With a repeated gap the
multiset has just one cyclic ordering up to rotation. This proves
the matching upper bound within the three-marker subclass.

The same construction with at least four distinct gaps gives
more than one fiber member even modulo reversal, since all
cyclic permutations of those gaps give the same deck until
a window can meet three markers. For example four gaps
\(d,d+1,d+2,d+3\), length \(4d+10\), give all six directed
necklaces (three up to reversal) at read length \(2d+3\).

## 3. Finite test of the unrestricted binary threshold

Directly enumerating binary necklaces and grouping their sorted
cyclic-window multisets shows that the same \(\lfloor2n/3\rfloor\)
sufficient length holds for **all** binary necklaces at lengths
\(6\le n\le17\). The largest failing read lengths, starting at
\(n=6\), are
\[
                  3,3,4,5,5,6,7,7,8,9,9,10.
\]
Replay: retain only the lexicographically least rotation of each
binary word. For each window length, sort the encoded windows from
all \(n\) starts and insert the resulting multiset into a map,
checking for repetition. Uniqueness propagates to higher lengths
by taking a marginal. The unrestricted upper bound beyond the
tested range is not asserted here.
