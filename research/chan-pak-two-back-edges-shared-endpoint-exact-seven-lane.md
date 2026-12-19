# Two reversals with a shared endpoint: exact 7 mod 8 lane

Complement [the four-distinct-endpoint classification](https://github.com/eliottcassidy2000/math/blob/07d7751db8fbed9acfa107dbd0441998430afe6b/research/hardy-chan-pak-two-back-edge-sevens-prime-classification.md). Start with a transitive order and reverse exactly two arcs with a common endpoint. Write a<b<c for their endpoints and x=b−a−1, y=c−b−1. Put O(k)=2^(k−1) for k≥1 and O(0)=0; put E(k)=2^(k−1) for k≥1 and E(0)=1. Exactly one of these cases occurs, up to converse:
```
common reverse tail c→a,c→b:  H=1+2[2^(x+y)−E(x)+O(y)]
chain c→b→a:                  H=1+2[O(x)+O(y)+E(x+y)].
```
In the common-tail formula, converse includes the common-head version with the gaps reversed.

**Proof.** Every directed cycle must contain a reversed edge, hence contains the common endpoint. Thus no two directed odd cycles are vertex-disjoint. The [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7) becomes H=1+2 times the number of directed odd cycles. For c→a,c→b, a cycle uses exactly one reversed edge. Its return path increases. For edge c→a, any odd subset of x+y+1 interior positions works except when b is selected with no later intervening vertex before c: the closing b→c would have been deleted. There are E(x) such exceptions. Edge c→b contributes O(y). For the chain, single-edge cycles give O(x) and O(y). A cycle using both reversed edges must use c→b→a consecutively, then an increasing return to c excluding b, with an even subset of the x+y other interior positions. No outside vertex can belong to these cycles.

**Residue consequence.** For the chain the only count at 7 mod 8 is 15, at {x,y}={1,2}. For the common-tail case, x=0 and y≥3 gives 3·2^y−1; x=1 and y≥3 gives 5·2^y−1; and x=2,y=1 gives 15. These are all: if a gap is zero substitute directly, while for x,y≥1 the three cases x=1,2,≥3 are immediate modulo eight. Combining with the distinct-endpoint result, the full spectrum at 7 mod 8 for **exactly two reversed arcs** is
```
{15} ∪ {3·2^y−1 : y≥3} ∪ {5·2^y−1 : y≥3}.
```
This gives, for example, primes 47, 79 and 191 within the two-defect class. It does not prove either exponential family has infinitely many primes. The common-tail boards realizing the two infinite sets are strong: c→a, and the interval between b and c contains vertices allowing every vertex to be reached from a and to reach c.

The [3·2^y−1 cyclic-shore count](https://github.com/eliottcassidy2000/math/blob/22dbbc448778c039a4c99611a6ced06722a8c20e/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md) is literal in the x=0 case. The pair {a,b} is a transitive first shore, the intermediate y vertices the second, and {c} is the return singleton. The x=1 line is a different geometry, not a parameter choice in that same a=2 shore. Other archive connections are [the marked single-seam exact response](https://github.com/eliottcassidy2000/math/blob/a7a971033691228ac261e30939a9a59828fa8116/research/hardy-chan-pak-exact-seam-response-complement-path-count.md), where the leftover path count often cannot be dropped, and the [Petersen port energy](https://github.com/eliottcassidy2000/math/tree/main/research), another example where sharing a named endpoint changes the answer.

## Any number of reversals at a common tail: a two-sided limiting shape

Let c be last in a transitive order with n predecessors. Reverse c's arcs to a subset indexed by a word s_1,…,s_n (1 means reversed). Require s_1=1,s_n=0 so the tournament is strong: the increasing order from 1 to n plus c→1 gives reach from c, and every predecessor reaches n→c. All odd cycles again meet c. For each pair i<j with s_i=1,s_j=0, a cycle chooses an even subset of the j−i−1 interior positions. So the exact formula at arbitrary defect count is
```
H=1+Σ_(i<j) s_i(1−s_j)·[2^(j−i−1)+1_(j=i+1)].
```
It has an explicit limiting distribution under independent fair interior bits. Put X_n=Σ_i s_i 2^(−i), Y_n=Σ_j (1−s_j) 2^(j−n−1). The signed-direction restriction has a very small price:
```
H/2^n = X_n Y_n + O(n/2^n)
```
uniformly over all words. The omitted terms i≥j have total O(n/2^n) by a geometric sum, and the adjacency correction has at most n occurrences. Keep only the first floor(n/2) digits of X_n and last floor(n/2) digits of Y_n. They use disjoint bits, and each extends with fresh fair digits to a uniform variable on [1/2,1]. Hence H/2^n converges to the product of two independent uniforms on [1/2,1], with a coupling error O(2^(−n/2)+n/2^n). Its limiting density at x is 4 log(4x) on [1/4,1/2] and 4 log(1/x) on [1/2,1], and zero elsewhere. This is a probability on labelled center orientations, not a claim that that many distinct path counts occur.

This supplies a literal two-sided binary/Ferrers-style read: the high-scale value uses independent opposite ends of the marked word, while the exact small correction detects the directed ordering and adjacency. In particular widening the allowed interval of counts and proving distinct target coverage are not the same step.

## The two extremes and all attaining words

Fix n and the numbers o ones and z zeros, o+z=n. Among the strong words beginning at 1 and ending at 0, the unique maximum is 1^o0^z. The unique minimum is 1·0^(z−1)·1^(o−1)·0 (or the same unique word when o=1 or z=1). To prove strictness, compare an adjacent rewrite 01→10, keeping both the earlier binary prefix P and the following suffix fixed. The two switched positions increase the score by P+2−b, with b the preceding bit (or 0 if absent), because at each zero the update adds the integer prefix plus the preceding bit. The new binary prefix after the swap is one larger. Each later zero therefore adds an additional power of two; only the first suffix position can incur a −1 correction from the change of preceding bit, and then its added power of two is 1. Thus every rewrite 01→10 increases H strictly. Sorting all digits yields the maximum; sorting just the interior in the opposite direction yields the minimum.

The exact values for o,z≥2 are
```
H_max = 2^n−2^o−2^z+3,
H_min = (1+2^(o−1))(1+2^(z−1)).
```
For o=1 or z=1 there is only one endpoint-preserving word and the count is 2^(n−1)+1. The formulas follow by summing the binary prefixes at zeros; the maximum can also be read as the earlier cyclic three-shore formula. Over all choices of o,z, both extremes are attained with the most balanced o,z. For n≥5 these are the only compositions attaining the global extremes, by strict minimization of 2^o+2^z (the boundary counts are larger than the minimum); the n≤4 cases are given by the explicit formulas. The extreme words are therefore sharply different layouts of the same number of marks. Nothing here implies that all odd integers between the extrema are covered.
