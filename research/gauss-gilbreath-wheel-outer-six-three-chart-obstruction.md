# Six labels, three pairs, and two hidden triangle checks

The wheel example at 18,540,463 and the exceptional symmetric-group tower suggest keeping two different readings of a lost mark. The precise group-side map is a **quotient**, not a tower step:
```
S6 = Inn(S6) < Aut(S6),     Aut(S6)/Inn(S6) ≅ C2 = S2.
```
Thus the tower grows from 720 to 1,440, while the quotient retains only which six-point action is used. The distinct size-two exception is Aut(S2)=1, since S2 is cyclic of order two. In fact Aut(S6) is complete: identify it with Aut(A6) by restriction (the centralizer of A6 in S6 is trivial and both automorphism groups have order 1,440). For a nonabelian simple group A, Inn(A) is the unique minimal normal subgroup of Aut(A): anything normal disjoint from it would centralize it, and this centralizer is trivial. An automorphism of Aut(A) therefore restricts to an automorphism of Inn(A); after composition with the corresponding inner automorphism it fixes Inn(A) pointwise, hence is itself trivial by the same centralizer argument.

## The first read: a two-element mark really does move all six

Use the [classical pentad action](https://arxiv.org/abs/0710.5916), as in the [existing cut/plane dictionary](https://github.com/eliottcassidy2000/math/commit/10ed6a4a04dee04c98b05613584ef5c8174de75a). An original pair is a transposition. Its outer image is three disjoint transpositions, a perfect matching of the other six labels. The three pairs are the three surviving *unoriented* charts. The stabilizer of the original pair is its centralizer. Under transport this is the whole matching stabilizer C2^3 ⋊ S3, so all three pair flips are independently possible. An equivariant rule cannot select one endpoint in each pair without external marks.

## The next read: every two matching charts pass, but the third can cost two

Choose three distinct original pairs that intersect pairwise. They form either the three edges of a triangle or a three-edge star (claw). Take the corresponding three matchings on the six pentads and require opposite binary labels across every matched edge.

* For both original types, any two matching charts give an alternating six-cycle, and their opposite-label requirements have a solution unique up to overall complement.
* All three matchings together form K3,3 if the original pairs form a triangle, and a triangular prism if they form a claw. The first case pays zero violated comparisons; the second costs exactly **two**, one in each triangular shore.

To prove this, for any two chosen intersecting pairs their transposition product has order three. Their image matchings cannot share an edge: if they did, the other four vertices would give a product of order at most two. So every pair is one alternating six-cycle, and the triple union is simple cubic. Its complement is 2-regular on six vertices, either C6 or C3+C3; the corresponding cubic graphs are the prism and K3,3.

A triangle in the triple union must use all three colors. Its presence can be tested by the fixed points of the ordered product of the three outer involutions: on a fixed point their three successive distinct-color edges give a triangle, and conversely a rainbow triangle has a traversal in that cyclic color order. For the original triangle the product is a transposition, whose outer image is fixed-point-free. For the claw it is a 4-cycle; its outer image has order four and odd parity, hence cycle type (4)(1)(1), giving triangles. In the prism, the two disjoint triangles each force one violation. Assign two colors on one shore with one monochromatic edge and put the complementary assignment on the vertical mates; this attains exactly two violations.

## Minimal missing data for arbitrary binary seam orientations

Write a bit on each of the prism's nine edges, and ask if the edge bits are differences of six vertex bits (over F2). The cycle space has dimension four. The three bicolored Hamilton cycles give only two independent checks because their sum is zero. The two triangle parities give exactly the other two checks. Indeed the sum of the two triangles uses all three colors, whereas every nonzero sum of the bicolored cycles uses exactly two; each individual triangle has odd length. The four checks form a basis. Once they pass, one marked vertex fixes the remaining global complement. Two extra binary checks are necessary after the pairwise bank by dimension. The all-ones edge report is a simple witness: every six-cycle reads zero and each triangle reads one.

Exact replay: enumerate the fifteen perfect matchings of K6, choose the six sets of five that partition its fifteen edges, then permute the six sets by the fifteen original transpositions. Testing all 64 binary labelings for each of the 20 original triangles and 60 original claws verifies the sharp zero/two cost.

## The prime block and scope

As an integer check around the reported block, the consecutive primes starting at 18,540,463 through 18,540,503 give the seven half-gaps (8,1,5,1,2,1,2). Their first six entries fold as
```
8 1 5 1 2 1
7 4 4 1 1
3 0 3 0
3 3 3
0 0
0
```
In particular a height-three ancestor can traverse a zero sibling without changing height, even though the next pairwise differences among the three equal reports are zero. Appending the seventh gap produces apex 3 at depth six. This is a supplemental positional check, not an identification of the wheel's missing positions with the six pentads. Nor is either local observation a counterexample to Gilbreath. The transferable statement is that a bank of separate and pairwise zero tests can miss exactly two independent joint checks. Applying that packet to the prime-wheel 6→2 height route still requires deriving its matching comparisons from the actual arithmetic registers.
