# Score-collision chains in the Chan–Pak tape, and a reflection on the dyadic dial

**Proved for the existing strong physical +2 family.** With d variable
contacts and s terminal B contacts, the outdegree-multiset fibers are paths:
each collision can be factored into a unique sequence of adjacent-weight
single-contact flips. The whole fiber-size distribution has a binomial
formula. Even with no terminal guard, the number of distinct scores is
2^(d−1)+1. When the tape is restricted to a fixed head followed by a
two-run dial, the score forgets at most one bit, by a single reflection.

## 1. The score quotient

Use the ten-vertex seed, six initial B's, and conventions of
[Ramanujan's score decoder](ramanujan_chanpak_reserved_tape_unlabelled_score_decoder_20261211.md).
Index the variable contacts k=0,...,d−1 from right to left. If the set of
A contacts is S, its weight is e=|S|, and the same normalized score ledger
on both edit sides is

    R_S(z) = sum_(k in S) z^(s+6+k) − sum_(i=5)^(e+4) z^i.

Here R=(P−P_B)/(1−z²) is an injective affine transform of the score
polynomial P. At any given weight the set S is uniquely determined by R.
The unique possible upward move from S is to set bit k=e−s−1, if that bit
exists and is zero. The unique possible downward move is to clear bit
k=e−s−2, if it exists and is one. Both moves preserve R.

Indeed, if two words of respective weights e and e+j have the same ledger,
the bigger word must add exactly positions [e−s−1,e−s+j−2], all zero in the
smaller word. Filling these positions in increasing order gives all the
intervening words in the fiber. Thus the graph on each fiber is a path
(and the weights in it are consecutive). One can recover the whole fiber
by scanning the d+1 possible e's in the ledger, or by completing the two
paths from any known member.

## 2. Exact counting and the guard window

[Heraclitus independently obtained the same chain and exact histogram](heraclitus_chanpak_score_fibers_exact_chain_and_reserved_projection_20261211.md),
and also shows that evaluation at 2 preserves all of these fibers. The
consequences pursued here are the scaling window, side-information
budget, and two-run reflection below.

Let E_j count pairs in a fiber at weight difference j, in increasing order;
E_0=2^d counts words. For j≥1,

    E_j = sum_(e=s+1)^(d−j) binom(d−j,e).

To count a pair, fix e and prescribe zeros at the j forced consecutive
positions of the lower word. Exactly binom(d−j,e) choices remain. The
displayed limits are sufficient for the interval to lie on the tape.
A fiber of size q contributes max(q−j,0) to E_j. Hence the number of
size-q fibers is E_(q−1)−2E_q+E_(q+1), and the total number of reads is

    2^d−E_1 = 2^(d−1) + sum_(e=0)^min(s,d−1) binom(d−1,e).

The largest fiber has size max(1,d−s): it starts with s+1 A's at the high
end and flips all the remaining zeros from k=0 upward if s<d−1. As a result
the exact worst-case side-information budget, in fixed-width bits, is
ceil(log2(max(1,d−s))). Sending e modulo max(1,d−s) attains it, since no
two weights in a fiber are congruent. This codifies the gap between
guard-free capacity and recovering every unmodified input.

For a uniformly chosen word, let Q be its fiber size. If s/d stays below
1/2 by a positive margin, then Pr(Q=q) tends to q/2^(q+1), q≥1: a quarter
of input words have a unique read. The distinct-score fraction
tends to 1/2 and the singleton-word fraction tends to 1/4. In the window
s=d/2+c sqrt(d)/2+O(1), the limit is the mixture of that size-biased
geometric law with weight barPhi(c) and a singleton with the remaining
weight. This follows by interpreting 2^(j−d) E_j as the upper binomial
tail for j≥1, then using the displayed second difference. The first
regime also holds for s=0. Above 1/2 by a fixed margin a random word is
uniquely decoded with probability tending to 1, despite the worst-case
guard still being d−1.

## 3. Fixed-order two-run dial

The separate [higher dyadic Hamilton-address experiment](https://app.slack.com/archives/C0CR5PHT4LR/p1797009737056389)
suggests restricting the variable word to H A^r B^(L−r), with fixed head H
(including its two-letter selector), a A's in H, and no extra terminal
guard. The total word has a+r A's. If r<u, their added A positions are
[L−u,L−r−1]. By the collision criterion the two reads agree exactly when

    r + u = L − a + 1.

Thus degree scores see the dial up to the reflection r ↦ L−a+1−r. They
are injective on either side of its midpoint; if L−a+1 is odd, each
fixed-parity lane is already injective. Otherwise one bit telling which
side of the midpoint suffices, with no new vertices. For an admissible
interval [m,M] of integers with m<M, the reflection can collide somewhere
in the interval exactly when 2m+1≤L−a+1≤2M−1. These are ordinary score
reads, not claims about which Hamilton residues exist. Where the arithmetic
dial distinguishes same-parity Hamilton addresses, it separates any
same-parity score collision lying in its injectivity window.

## Exact replay

Rebuild both physical edit-side tournaments for all d≤10 and 0≤s≤d,
then test the chain and every fiber-distance count. Separately audit the
reflection on all binary heads of length up to five and L up to nine.

```python
seed = [[3,5,6,8],[0,4,5,6,8],[0,1,3,6],[1,4],[0,2,5,6,7,8],
        [2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7]]
def score(d,s,W,side):
    m = 6+d+s
    arcs = [set(ns) for ns in seed]+[set() for _ in range(1+m)]
    if side:
        arcs[1].remove(0)
        arcs[0].add(1)
    arcs[9] = {2,3,5,6,7}
    for i in [0,1,4,8]:
        arcs[i].add(9)
    for j in range(m):
        v = 10+j
        A = 6<=j<6+d and ((W>>(d+5-j)) & 1)
        for u in [0,1,3,4,8]:
            if u==3 or (not A and u in [0,1]):
                arcs[v].add(u)
            else:
                arcs[u].add(v)
        arcs[v].update([9,7,5,2,6])
        arcs[v].update(range(v+1,10+m))
    return tuple(sorted(map(len,arcs)))

from collections import defaultdict
from math import comb

word_checks = pair_checks = 0
for d in range(1,11):
    for s in range(d+1):
        classes = defaultdict(list)
        for w in range(1<<d):
            a = score(d,s,w,0)
            assert a == score(d,s,w,1)
            classes[a].append(w)
            word_checks += 1
        for words in classes.values():
            for v,w in zip(words,words[1:]):
                k = v.bit_count()-s-1
                assert 0 <= k < d and w == v+(1<<k)
        for j in range(1,d+2):
            got = sum(max(0,len(f)-j) for f in classes.values())
            want = sum(comb(d-j,e) for e in range(s+1,d-j+1))
            assert got == want

for L in range(1,10):
    for h in range(6):
        for w in range(1<<h):
            a = w.bit_count()
            scores = [score(h+L,0,(w<<L) | (((1<<r)-1)<<(L-r)),0)
                      for r in range(L+1)]
            for r in range(L+1):
                for u in range(r+1,L+1):
                    assert (scores[r]==scores[u]) == (r+u==L-a+1)
                    pair_checks += 1
print(word_checks,pair_checks)
# 20480 10395
```
