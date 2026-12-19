# Every even self-converse tournament misses 3 modulo 4

The [one-seam obstruction](https://github.com/eliottcassidy2000/math/blob/a49c0c06d0a8892e3f94e992331eff0b568979b0/research/hardy-chan-pak-single-mirror-seam-difference-of-squares.md) is not specific to the seam. **Every self-converse tournament of even order has Hamilton-path count 1 mod 4.** An exact mod-eight refinement is
```
h(T) ≡ 1+4 I  (mod 8),
```
where I counts unordered mirror pairs {C,C*} of nontrivial odd directed cycles that intersect. Therefore trying more seam switches or arbitrary owner signings cannot recover the 3 mod 4 values if both even order and self-converseness are kept. [Weil's odd middle-vertex construction](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md) genuinely changes that constraint.

## Proof

An automorphism group of a finite tournament has odd order: a nontrivial involution exchanges some pair of vertices, which would reverse the arc on that pair. Any anti-automorphism β on a tournament of order at least two has even order, and β² has odd order. Raising β to the odd part of its order produces an involutive anti-automorphism α. Such an α has at most one fixed vertex, because an arc between two fixed vertices could not reverse. Thus for even order it has none.

The [Grinberg–Stanley cycle expansion](https://arxiv.org/abs/2307.05569) expresses h(T) as the sum of 2^k over collections of k vertex-disjoint nontrivial odd directed cycles, including the empty collection. Cycles are directed and counted up to cyclic rotation. Modulo 8 only k=0,1,2 survive. The involution C↦C* applies α and reverses the directed cyclic order. No odd cycle is fixed, since its odd vertex set could not be a union of α-pairs. Let N be the total number of mirror-pair orbits of odd cycles, and D the number of those pairs whose member cycles are disjoint. The k=1 term is 4N. The involution on unordered disjoint two-cycle collections fixes exactly those D pairs, so k=2 contributes 4D mod 8. As N−D=I, the claimed formula follows.

For odd-order self-converse tournaments the same argument at mod 4 says that h(T)≡3 precisely when the number of mirror-fixed odd directed cycles is odd. Each such fixed cycle necessarily passes through the fixed middle vertex. That is a criterion, not a claim that all admissible odd numbers can be realized.

Direct checks used 60 signed-owner tournaments on 2,4,6,8,10 vertices: independent subset DP evaluated h(T); directed simple odd cycles were enumerated once each starting at their least index, and a cycle was marked if its vertex mask met its α-image. The marked cycle count equals 2I. Both residues 1 and 5 mod 8 occurred and all agreed with the formula.
