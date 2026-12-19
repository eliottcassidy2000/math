# Arbitrary odd-cycle replacement graphs: cliques and the exact local degree law

Extend the [six-vertex pentagon census](https://github.com/eliottcassidy2000/math/blob/ed33ff8bfaae9cfbed4fdb40c352994c222761a8/research/pentagon-replacement-graphs-six-tournament-vertices.md) and its [one-spare parity argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4365c1fac51823533e4da42f5bd925622f438507/research/shifted-tournament-second-characteristic-resonance-replacements.md). Let p≥3 be odd, and join two directed p-cycles in an n-vertex tournament if a one-slot vertex replacement transforms one cyclic ordering into the other. Every clique of size at least two comes from a **single directed core path** on p−1 vertices: the members insert different spare vertices into the same gap. Consequently the neighborhood of a vertex is a disjoint union of cliques, one per replacement slot that accepts at least one spare.

For a core path P=(x₁,…,x_(p−1)), set t(P)=#{y outside P: x_(p−1)→y→x₁}. The number of k-cliques for k≥2 is exactly ∑_P binom(t(P),k). On a uniformly random labeled tournament its expectation is
```
(n)_(p−1) · binom(n−p+1,k) · 2^(−(p−2+2k)).
```
This counts the p−2 core arcs and the two distinct arcs per inserted vertex. The k=2 term is precisely the replacement-pair statistic used in the [next characteristic coefficient](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dfa904e1498ca52196646f41c44c66b199d34f61/research/euler-shifted-tournament-resonance-next-coefficient.md). The higher terms distinguish slots with several potential replacements from the same total edge count.

## Why a clique stays in one slot

Each edge preserves a unique directed core path, since the exchanged cycle labels are identified and removing the relevant slot fixes the path order. Consider a triangle in the replacement graph. The underlying vertex sets are three distinct p-sets with all pair intersections of size p−1. They either share a common core p−1 set, or their union has size p+1: fix the first adjacent pair and check whether the third set includes their intersection. In the second case, the graph on cycles confined to those p+1 vertices is bipartite. Assign parity to the permutation obtained by writing the cycle then its omitted vertex. Rotating the p-cycle does not change parity for p odd, while a replacement transposes the omitted label and one cycle label. Thus a triangle cannot occur there. In the first case the common p−1 labels give the same core path by edge preservation, including its slot. Any larger clique then uses the same core by applying this to an anchored edge and each other vertex. This proves the neighborhood decomposition and the sum.

## The degree at one named cycle

Condition a uniform tournament on containing a particular directed cycle C. For each spare y, encode B_i=[x_i→y], i modulo p. The legal slots count 1→0 transitions in the stride-two version of B, because replacing x_i requires B_(i−1)=1 and B_(i+1)=0. Since p is odd, stride two visits every index once. If the binary circular word has 2j transitions in total there are j legal slots and there are exactly 2 binom(p,2j) such words: choose the transition edges and the initial bit. The bits for distinct spare vertices are independent. Therefore the degree generating function is
```
( 2^(1−p) · sum_(j=0)^((p−1)/2) binom(p,2j) z^j )^(n−p).
```
In particular the sharp degree bound is (n−p)(p−1)/2, and the conditional mean is (n−p)p/4. The exact law distinguishes the cyclic-slot constraint from a sum of independent per-slot Bernoulli tests.

Independently enumerated all edges and triangles and compared the core-path counts on 1,278 reproducible finite tournaments of sizes 6–8 (p=3,5). This is a finite tournament law following the [marked-label atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), not an arithmetic descent or Chan–Pak theorem.
