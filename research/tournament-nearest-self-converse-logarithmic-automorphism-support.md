# Every nearest self-converse chart of a random tournament moves only O(log n) vertices by ordinary automorphisms

26 December 2026. Extends the [quadratic perpendicular depth theorem](https://github.com/eliottcassidy2000/each-problem/commit/ee31e643c30fc6aece10af743d678a58bc4acb9f) and addresses the question whether [zero-halo order-25 anchors](https://github.com/eliottcassidy2000/math/commit/76f78c6dff778e6e419ba211bcd8e65afc98d376), or their transitive towers, capture a positive fraction of nearest symmetry charts.

**Theorem.** For a uniform labeled random n-tournament, with probability 1-o(1), *every* self-converse tournament minimizing arc-flip distance has an ordinary automorphism group fixing all but O(log n) vertices pointwise. The statement is simultaneous over all nearest minimizers, not about a particular choice among ties. In particular no nearest self-converse tournament is vertex-transitive for sufficiently large n on that event, so zero-halo anchors do not capture a positive asymptotic fraction. The ordinary groups need not be trivial; the theorem does not classify the residual logarithmic support.

We give a stronger comparison than counting all symmetric boards against a Hamming ball: compare each extra-symmetry chart with its *own* anti-involution chart. Only the edges touching the additional ordinary group support can change this distance.

## 1. A small named generator register for vertex orbits

Let G be any finite permutation group on n names. Suppose a subgroup H has B vertex orbits and G has k. Choose g uniformly from G and join it to H. If an old H-orbit S remains a single unchanged block in the enlarged orbit partition, g(S)=S. Within its containing G-orbit of size t, each g-image of one named point is uniform, so this event has probability <=|S|/t. Summing over H-orbits within that G-orbit gives expected unchanged block count <=1. Therefore the expected number U of unchanged blocks is <=k.

Every other enlarged block contains at least two old blocks. The new count B' is at most U+(B-U)/2, giving E(B'-k)<= (B-k)/2. Some choice of g achieves this contraction. Starting with the identity subgroup and iterating, at most ceil(log_2(n-k+1)) elements of G generate a subgroup with exactly the same vertex orbit partition as G. If only m sites are moved by G, run the same argument on that support and use at most ceil(log_2(m+1)) ordinary permutations, all fixing the other names. This works for arbitrary groups and does NOT claim to generate the full group.

For any self-converse tournament let G be its ordinary automorphism group and a an anti-involution (an anti-automorphism has an involutory odd power since its square belongs to the odd-order ordinary group). The support S of G and its complement are preserved by a, because a normalizes G. Choose H as in the preceding paragraph, and set K=<H,aHa>. Then K is normalized by a, is a subgroup of G, and has precisely the same vertex orbits and support S. Thus the extra symmetry can be certified using at most ceil(log_2(m+1)) named permutations supported on S, together with one anti-involution.

## 2. Substantial expected extra distance on the moved edge bank

Let m=|S|, N=binom(n,2), and M=N-binom(n-m,2) the number of unordered edges touching S. Then M>=m(n-1)/2. Fix an admissible choice of K and a as above, *independent of the random input for now*. A chart C(K,a) is the set of orientations preserving every k in K and reversing under a. Admissibility means this chart is nonempty; inconsistent sign systems may be ignored. The chart C(a) requires only reversal under a.

On unordered edges the group <K,a> acts by permutations with specified orientation signs. An admissible orbit of size s has exactly two legal orientation assignments, mutual complements. For uniform fair input the minimum number of edits on it has distribution min(Bin(s,1/2),s-Bin(s,1/2)). Different edge orbits give additive minimum costs. Write

    e(s)=E min(Bin(s,1/2),s-Bin(s,1/2)).

Then e(3)/3=1/4, and e(s)/s>=5/16 for every s>=4. Indeed e(4)/4=5/16, and e(s)/s is nondecreasing: for independent symmetric signs, use Jensen comparing the mean of s+1 signs to the average of its s+1 leave-one-out means.

Every K-edge orbit touching S has size >=3, because K has odd order, and a singleton unordered edge would force both endpoints fixed (no ordinary automorphism swaps two vertices in a tournament). The involution a permutes these K-orbits. Paired orbits contribute combined size >=6, while an a-stable K-orbit can have size three. Such small stable orbits are few, by retained vertex marks:

* Ordinary vertex orbits have odd cardinality. An a-stable one must contain an a-fixed vertex. An anti-involution fixes at most one vertex, since it cannot fix both ends of an arc. Thus at most one ordinary vertex orbit is a-stable; all others are in pairs.
* A stable K-edge orbit has its unordered pair of vertex orbit labels stable under a. It is consequently either within that single stable vertex orbit, or runs between two paired vertex orbits. Pairs of distinct individually stable vertex orbits cannot occur.
* Within a vertex orbit of size t, the number of K-orbits on unordered internal edges is at most (t-1)/2: fix a first vertex in each ordered orbit, then pair reverse ordered orbits, which never coincide in a tournament-preserving group. Between paired vertex orbits of size t, their edge-orbit count is at most t, by fixing one endpoint.
* Restricting to edge orbits touching S gives at most m/2 a-stable edge orbits altogether.

Hence at most 3m/2 coordinates belong to combined edge orbits of size 3. All other moved-bank coordinates lie in orbits of size >=4. The chart C(a) alone costs at most M/4 in expectation on this bank, since its nonfixed edge coordinates are in pairs and its fixed coordinates cost zero. The additional cost therefore obeys

    E[D(C(K,a))-D(C(a))]
    >= (M-3m/2)/16 >= M/32       (n>=7).

Here D denotes minimum arc-flip distance from the random input to the specified chart. Crucially the distance difference is entirely determined by the M independent fair arcs touching S: on the complement K fixes every vertex and both charts impose exactly the same signed a-relations. No outside-bank constraint couples back into the moved bank, since S is a-invariant.

## 3. Uniform bound by concentration on the *difference*

Each input bit on the moved bank changes either minimum distance by at most one, so their difference is 2-Lipschitz in each of the M independent bits. Bounded differences then gives

    Pr[D(C(K,a))<=D(C(a))] <= exp(-M/2048)
                                   <= exp(-m(n-1)/4096).

This is much stronger for small support than separately concentrating each of the two large distances using all N bits. The latter would only give a square-root-scale support bound.

Now union over every possible support S of size m, an anti-involution a (at most n! choices), and the short register of ordinary permutations supported on S that generate H. The number is at most

    n! binom(n,m) (m!)^(ceil(log_2(m+1))+1),

allowing identity padding or shorter lists. The normalization K=<H,aHa> is deterministic from the register. Its logarithm is at most n ln n+O(m log^2 n) with an absolute constant. For m>=16384 ln n and sufficiently large n, multiplying by the preceding tail bound gives exp(-Omega(n ln n)) uniformly, and summing over all m is still o(1). (The displayed constant is deliberately loose; this is an asymptotic O(log n) result.)

If a nearest self-converse minimizer had ordinary motion support m above that bound, use its G, a, and compressed H register. The minimizer belongs to C(K,a) subset C(a) subset the SC locus. Its distance equals the global nearest SC distance, so both D(C(K,a)) and D(C(a)) must equal this minimum. But the high-probability simultaneous inequality just proved says D(C(K,a))>D(C(a)) for every such register. Contradiction.

This establishes logarithmic motion support for all nearest SC boards. In particular, at odd n>=7 the zero-halo pair-swap criterion implies vertex transitivity, so m=n. Even a transitive zero-halo family with arbitrarily many isomorphism classes cannot be nearest with nonvanishing probability. The argument excludes a structural property, not merely a fixed sparse anchor list. It is also compatible with the [lexicographic zero-halo towers](https://github.com/eliottcassidy2000/each-problem/blob/9494f94b9960a1d1b30e16f7eaecfd80c46da410/tournament-reconstruction/noncirculant-zero-halo-lexicographic-towers.md): those are special, valid anchors, but not typical closest projections.

## 4. Exact finite bank replay

An independent finite signed-orbit audit used odd n=7,9,...,49 and all 1<=r<=floor(n/3). The ordinary group is generated by synchronized rotation on r disjoint triples (m=3r), and the anti-involution pairs triples by reflection, reflecting the final unpaired triple if needed; it pairs all remaining sites in order, fixing at most one. In 198 cases every signed orbit system was admissible, every stable-K-edge-orbit count obeyed <=m/2, and exact binomial mean gaps exceeded M/32. For n=25 examples:

|r|m|M|stable moved edge orbits|E D(K,a) on bank|E D(a) on bank|
|---:|---:|---:|---:|---:|---:|
|1|3|69|1|23.4375|17|
|4|12|222|6|74.625|54|
|8|24|300|12|99.75|72|

The proof is not restricted to these cyclic examples. Replay below uses rational means and signed orbit propagation.

```python
from fractions import Fraction as F
from itertools import combinations
from math import comb
checks=0
for n in range(7,50,2):
 for r in range(1,n//3+1):
  m=3*r
  g=[i-i%3+(i+1)%3 if i<m else i for i in range(n)]
  a=[0]*n
  for b in range(r):
   nb=b^1
   if nb>=r:nb=b
   for j in range(3):a[3*b+j]=3*nb+(-j)%3
  for i in range(m,n):
   nj=(i-m)^1
   a[i]=m+nj if nj<n-m else i
  pairs=list(combinations(range(n),2));ids={p:i for i,p in enumerate(pairs)}
  def key(u,v):return ids[tuple(sorted((u,v)))]
  def traverse(seed,ps):
   signs={seed:0};q=[seed]
   for k in q:
    u,v=pairs[k]
    for p,neg in ps:
     j=key(p[u],p[v]);sg=signs[k]^neg^(p[u]>p[v])
     if j in signs:assert signs[j]==sg
     else: signs[j]=sg;q.append(j)
   return q
  seen=set();stable=0
  for k,(u,v) in enumerate(pairs):
   if k in seen:continue
   q=traverse(k,[(g,0)]);seen.update(q)
   if (u<m or v<m) and key(a[u],a[v]) in q:stable+=1
  assert 2*stable<=m
  seen=set();M=0;E=F(0);Ea=F(0)
  for k,(u,v) in enumerate(pairs):
   if u<m or v<m:
    if key(a[u],a[v])!=k:Ea+=F(1,4)
   if k in seen:continue
   q=traverse(k,[(g,0),(a,1)]);seen.update(q)
   if u<m or v<m:
    s=len(q);M+=s
    E+=F(sum(comb(s,j)*min(j,s-j) for j in range(s+1)),2**s)
  assert M==comb(n,2)-comb(n-m,2)
  assert E-Ea>=F(M,32)
  checks+=1
assert checks==198
```

## Connections

The [signed stabilizer prime-square calculation](https://github.com/eliottcassidy2000/math/commit/76f78c6dff778e6e419ba211bcd8e65afc98d376) separates named automorphism orbits from unmarked class counts. The [low-Walsh spectral cluster result](https://github.com/eliottcassidy2000/each-problem/commit/aca52d67c230bd0cf98aaade11ebab96329eb950) concerns a different consequence of erasing edge weights; here retaining the orbit-register makes a quantitative distance comparison possible. The [regular-score fixed-deletion rare-event theorem](https://github.com/eliottcassidy2000/math/commit/6df7d39dac40f1fcfc761e8401d2ca439c86dc87) yields a separate triple-module mechanism under a different sampling measure. Whether the residual O(log n) support is typically zero for *all* minimizers remains a sharper question. No Chan–Pak assertion follows.
