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
