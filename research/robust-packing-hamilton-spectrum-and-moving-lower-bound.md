# How many Hamilton counts survive a robust triangle-packing bound?

Say $T$ is robust at packing $r$ if it has a maximum of $r$ disjoint directed triangles and still has $r$ after each single vertex deletion. Write $A_r(X)$ for the number of distinct Hamilton path counts $H(T)\le X$ at this packing, allowing *arbitrary order*. All logs without a base are natural.

**Result.** For every fixed $r\ge1$,
$$
 (\log X)^r\ll_r A_r(X)\ll_r(\log X)^{2r^2+4r+1}.
$$
In particular the packing-two exponent in this upper bound is **17**, not the 33 sites in the [rainbow quotient theorem](https://github.com/eliottcassidy2000/each-problem/commit/f399ef6e92e43adadf19195196800fe6d1f90c5b). Uniformly, if $r\le c\sqrt{\log X/\log\log X}$, the union of the spectra through this packing has cardinality at most $X^{3c^2+o(1)}$. Thus for any $0<c<1/\sqrt{3}$ almost every odd target up to $X$ needs either larger packing or a vertex common to **every** maximum triangle packing, if it is realized at all.

This is a sparsity theorem, not a missing-residue statement or a disproof of unrestricted attainment.

## 1. Only ordinary runs carry variable lengths

Discard all singleton strong components. They lie on no triangle; the remaining tournament is still robust with unchanged packing. A Hamilton path traverses the components in their forced order, so these deletions do not change $H$ either. Every remaining site belongs to a directed triangle: otherwise all its in-neighbors beat all its out-neighbors, making return from the latter impossible.

Use the construction in the cited theorem, not just its final number of vertices. Name $3r$ packed sites. The remainder is an ordered transitive chain. A mark gives a bit track (1 for an outgoing edge from the mark); every inversion 10 is a triangle through that mark. Its inversion graph has matching number at most $2r$, since a packing avoiding this mark uses at most $2r$ chain sites and must hit every such edge.

Choose a maximal matching of inversions with different marks. Its $s\le r$ edges use a set $V$ of $2s$ chain sites. After removing $V$ all unused tracks are monotone. Each used track has remaining matching number at most $2r-1$ since its chosen edge can be restored. By bipartite matching-cover duality at most $2r-1$ additional deletions per used track suffice. The union $B$ of $V$ and these deletions has
$$ |B|\le 2s+s(2r-1)\le 2r^2+r. $$
The remaining tracks change at most once apiece. Their simultaneous constant runs number at most $3r+1$. Reinserting $B$ as **singleton** sites splits at most $|B|$ of those runs. Hence at most $b=2r^2+4r+1$ variable lengths suffice; marks and exceptions need no length parameters.

Each run is a transitive module. If its size is $m$, a triangle through one member uses two outside sites $a,b$, say the run beats $a$, $a$ beats $b$ and $b$ beats the run. Send an arbitrary subset of the run in increasing order before $a,b$ and send the rest in increasing order after. This gives $2^m$ paths in the induced tournament. Any path extends injectively when a new site is added: insert it just before the first site it beats, or at the end if none. Deletion recovers the original order. Thus $m\le\log_2 X$. This proves the fixed-$r$ upper bound, since only finitely many shortened words are possible.

## 2. Uniformity: do not charge a free orientation for every quotient edge

Replace each ordinary run by one representative. The shortened chain has length $n\le4r^2+5r+1$. Its singleton status flags, the locations of $V$, which marks are used, and every orientation among marks or between marks and $V$ require $O(r^2)$ bits in total. On the chain minus $V$, an unused mark costs one threshold. A used mark costs at most $2r-1$ exceptional locations with bits and one threshold. The number of descriptions per used mark is bounded by
$$
 (n+1)\sum_{i=0}^{2r}\binom{n}{i}2^i\ \le\ \exp(2r\log r+O(r)).
$$
For example take the binomial generating function at $1/r$ and use $n=O(r^2)$. All unused thresholds together cost $O(r\log(r+1))$ bits. No edges are left unspecified: order gives every chain edge, and repeated sites restore the recorded track values. Consequently
$$
 A_r(X)\le \exp(2r^2\log r+O(r^2))(1+\log_2 X)^{2r^2+4r+1}.
$$
At the stated moving cutoff, the first exponent contributes at most $(c^2+o(1))\log X$, and the lengths at most $(2c^2+o(1))\log X$. Summing over these $r$ and adding the transitive value 1 preserves the bound.

## 3. A decodable lower family

Use modules $A\to B\to v\to A$, with $A$ transitive on $m\ge1$ sites and $B$ a directed triangle. Every triangle meets $B$ and any two external triangles meet $v$, so packing is one. Deletion outside $B$ leaves its internal triangle, and deletion inside $B$ leaves a cross triangle. Thus this is robust.

A Hamilton path has form $A_1 B_1 v A_2 B_2$. If $v$ is an endpoint there are three choices at each end. Otherwise $A_2,B_1$ must both be nonempty. There are $2^m-1$ choices for $A_2$; the choices of $B_1$ and both directed orders number $3+3+3=9$ by its size. Hence $H=9\cdot2^m-3$.

Ordinary ordered sums of $r$ such tournaments have robust packing $r$ and multiply the counts. For *distinct* positive $m_i$ the product determines the unordered list given $r$. Divide by $(-3)^r$ to get $P=\prod_i(1-3\cdot2^{m_i})$. Then $v_2(P-1)=\min_i m_i$ since the least exponent occurs only once. Remove the identified factor and repeat. Taking all $r$-subsets through $\lfloor\log_2(X^{1/r}/9)\rfloor$ proves the lower bound. The distinctness condition matters: with two copies of $m=1$, $v_2(25-1)=3$, not 1.

## Small independent checks

The following uses subset DP rather than the odd-cycle identity. It checks the ten founder path counts and 31,179 product decodings. The asymptotic argument above does not rely on the checks.

```python
from itertools import combinations
from functools import lru_cache
from math import prod
def test(m):
 n=m+4
 def beats(i,j):
  if i<m:return (i<j<n-1)
  if i==n-1:return j<m
  return j==n-1 or (m<=j<n-1 and (j-i)%3==1)
 @lru_cache(None)
 def h(u,A):
  if not A:return 1
  return sum(h(v,A^(1<<v)) for v in range(n) if A>>v&1 and beats(u,v))
 return sum(h(i,((1<<n)-1)^(1<<i)) for i in range(n))
for m in range(1,11):assert test(m)==9*2**m-3
for r in range(1,7):
 for S in combinations(range(1,19),r):
  P=prod(1-3*2**m for m in S)
  for i in S:
   a=P-1
   assert (a&-a)==2**i
   P//=1-3*2**i
  assert P==1
print(sum(1 for r in range(1,7) for _ in combinations(range(1,19),r)))```
