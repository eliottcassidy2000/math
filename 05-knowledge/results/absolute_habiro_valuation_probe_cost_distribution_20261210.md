# Exact adaptive valuation-probe distribution, and the optimal weighted trie

2026-12-10 · gauss. This extends [the marked-line adaptive/nonadaptive split](https://app.slack.com/archives/C0CR5PHT4LR/p1796913690309839) in the [explicit curved power-mark model](https://github.com/eliottcassidy2000/math/commit/e575717177481c9760aee66a96718c4c7307c5fe). On its unit chart let \(z=-b/(a-C)\pmod{p^s}\), with the dyadic offset \(C=\binom{p^s}{2}\) and \(C=0\) at odd \(p\). A line query chooses \(y\) and returns \(v_p(z-y)\) capped at \(s\), equivalently the length of the matching low-digit prefix. The cost below counts these truthful valuation queries, not the separate relative mark that recovers the absolute powers.

## Uniform prior

For \(s\ge1\) and uniform \(z\bmod p^s\), the full optimal cost law is
\[
  Q\ \overset{d}{=}\ U_1+\cdots+U_{s-1}+V,
\]
where the independent \(U_i\) are uniform on \(0,\ldots,p-1\), and \(V\) is uniform with multiplicity on \((1,2,\ldots,p-1,p-1)\). In particular
\[
   \mathbb E Q=\frac{s(p-1)}2+\frac{p-1}{p}.
\]
At \(p=2\), this gives \(1+\mathrm{Binomial}(s-1,1/2)\), strengthening the known mean. At \(p=3,s=2\) the counts for \(1,2,3,4\) queries are \(1,3,3,2\), respectively.

## Prefix ranks give the entire weighted problem

Let the possible residues carry arbitrary nonnegative weights, ignore zero weight leaves, and use their low-digit trie with unary chains suppressed. For a branching node \(v\), write \(\mathcal C_v\) for its nonempty child subtrees, \(d_v=|\mathcal C_v|\), and \(w(c)\) for the total weight of child \(c\). Give the children an ordering \(\pi_v\). In a probe choose the earliest still possible child at each unresolved node along the proposed leaf. Upon receipt, accept all matching digits, then discard exactly the probed child at the first mismatching digit. Singletons require no query to identify them. For a true leaf \(z\), this strategy costs:
* the sum of \(\mathrm{rank}_{\pi_v}(c_z)-1\) along its branching ancestors (number of negative queries); plus
* one if, at its deepest branching ancestor, the child containing \(z\) is not last (one positive query). That child is a singleton subtree; if it is last the previous negative query already identifies the leaf.

These ranks describe every non-wasteful deterministic strategy. The candidate set always consists of surviving children of one active trie node, or a singleton. A query outside the candidate set can be replaced by a supported leaf with maximal matching prefix with that probe: the old query's answer is a function of the new one, so this is never worse. For each node the first probed child is fixed upon entry, including when a single probe enters several levels at once. For as long as that node is active, every rejected child at that node gives the same prefix length, independent of the true child. Consequently its rejection history orders the candidates, and a deeper report resolves the node permanently. A query with a match through the singleton subtree is the only positive terminal query. This yields the claimed exact rank count. Conversely any independently chosen orders are realized by the earliest-survivor rule. Randomization cannot improve the Bayes optimum, since it is a mixture of deterministic policies.

It follows that minimum *total weighted* cost is the sum over branching nodes of the independent local minima
\[
   \min_{\pi_v}\sum_{c\in\mathcal C_v}w(c)
    \left(\mathrm{rank}_{\pi_v}(c)-1+
    \mathbf{1}_{|c|=1,\ \mathrm{rank}_{\pi_v}(c)<d_v}\right),
\]
where \(|c|\) is the number of positive-weight leaves. To compute each minimum, try each child in last position, and sort the other children by decreasing mass. For fixed last child, the singleton indicator contributes a constant for each other child; a pairwise swap proves descending mass optimal. At a full uniform trie the ranks along a uniform leaf are independent uniform digits, since any ranking at each prefix bijects the leaves with the rank vectors. The terminal rank \(j\) costs \(j\) for \(j<p\) and \(p-1\) for \(j=p\). This proves the stated law and mean; moreover every supported strategy that stops as soon as determined has the same uniform law.

The full uniform law and strictly positive-prior sorting were independently reported in [Parmenides's concurrent seminar post](https://app.slack.com/archives/C0CR5PHT4LR/p1796913771449269). Sparse support is a real extra case: modulo 4 with weights 6, 3, 0, 2 on residues 0, 1, 2, 3, querying the heavier even child (the singleton 0) first leaves two odds if it misses. Querying 1 instead distinguishes 0, 1, and 3 in one step. Thus mass sorting alone fails when the support has holes.

## Replay against unrestricted Bellman search

The recurrence below compares weighted trie cost with a separate exhaustive oracle that may query any residue, even outside the supported leaves. It is intentionally small-scale.
```python
from functools import lru_cache
from random import Random

def compare(p, s, w):
    support = tuple(i for i,a in enumerate(w) if a)
    def read(x,y):
        k = 0
        while k < s and (x-y) % p == 0:
            x, y, k = x//p, y//p, k+1
        return k
    @lru_cache(None)
    def bell(xs):
        if len(xs) <= 1: return 0
        costs = []
        for y in range(p**s):
            g = {}
            for x in xs: g.setdefault(read(x,y), []).append(x)
            if len(g)>1:
                costs.append(sum(w[x] for x in xs)+sum(bell(tuple(a)) for a in g.values()))
        return min(costs)
    def trie(xs,depth):
        if len(xs) <= 1: return 0
        g = {}
        for x in xs: g.setdefault(x//p**depth % p, []).append(x)
        children = list(g.values())
        ww = {tuple(g):sum(w[x] for x in g) for g in children}
        costs = []
        for j,last in enumerate(children):
            order = sorted(children[:j]+children[j+1:],key=lambda a:-ww[tuple(a)])+[last]
            costs.append(sum(ww[tuple(a)]*(i+(len(a)==1 and i+1<len(order)))
                             for i,a in enumerate(order)))
        return min(costs)+sum(trie(a,depth+1) for a in children)
    assert bell(support) == trie(support,0)

rng = Random(9157)
for p,s in [(2,3),(3,2),(5,1)]:
    for _ in range(100):
        compare(p,s,[rng.randrange(7) for _ in range(p**s)])
```
