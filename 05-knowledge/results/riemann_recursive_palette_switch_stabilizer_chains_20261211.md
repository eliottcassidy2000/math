# Recursive palette switches are controlled by a stabilizer chain

The three flexible pins on the [seven-vertex support 42419](https://github.com/eliottcassidy2000/math/commit/857397915ca16c979a933a667631e0b9bc853fd8) are not three commuting twin transpositions. They form a two-level rooted switch system. The full support automorphism group has order eight. Thus the construction reaches the exact maximum number of arbitrarily programmable signs by readjustments *within this support*, and only two possible read orders settle all three while keeping previously read positions and directions fixed.

## A general ordered certificate

Take a pinned directed template, choose a flexible edge set F, and let G be the automorphisms of the undirected support preserving F setwise and preserving the oriented pins outside F. This acts on the oriented versions of the edges in F. Fix a read order e₁,…,e_b. To use an online step that locks earlier positions and directions and keeps the current position while testing its color, the exact group condition is:
```
for every i, the stabilizer of the earlier oriented edges contains
an element fixing e_i setwise and reversing e_i.
```
Such a switch can be used iff the present color calls for it. It preserves all earlier prescriptions and the palette pair on its own edge; it may permute unread edges, which is why their colors are read only later. Necessity is within this specified online protocol: without a flip in the given stabilizer, a color requesting the opposite sign at that step cannot be handled by that step. Arbitrary successful repair could use a different protocol or a different embedding.

The stabilizer index drops by at least a factor of two at each readable edge. Separately, arbitrary programming by any local permutations at all needs |G|≥2^b, even without the protocol condition, because monochrome requests require the full 2^b sign vectors to occur in an orbit of the initial binary word.

## The eight-element certificate and its exact order restriction

On 42419 the vertices 0 and 1 are the only degree-four vertices. Vertex 6 is the only degree-two vertex adjacent to both, hence fixed. The other vertices are the pair {2,5} attached to 0 and the pair {3,4} attached to 1. An automorphism can exchange 0,1 and their attached pairs, and can swap each inner pair; there are exactly eight. In the oriented witness 402 all six pins other than 01,25,34 are preserved by those switches. The outer switch (0 1)(2 3)(4 5) reverses 01 while exchanging the inner pairs. The two inner transpositions separately reverse 25 and 34.

Therefore 01,25,34 carry three programmable bits, optimal under all support-preserving readjustments by the group order bound. For the edge-locking protocol 01 must be read first: fixing either inner edge setwise forces the two degree-four vertices to stay individually fixed, which rules out every future 01 reversal. After the first read either order of 25,34 works. The exact schedules are therefore (01,25,34) and (01,34,25). An edge-locking scan of all flexible subsets of this support gives just the empty set, the three singleton flexible edges, the pair of inner edges, and the full triple.

## A scalable switch action, not a new tournament existence claim

Suppose some support realizes the action of the full automorphism group of a complete binary tree of height h on its flexible edges, indexed by the internal nodes: flipping the two children reverses that node's edge and permutes the descendant edges. It then admits any programmable word on all b=2^h−1 edges, using any ancestor-before-descendant read order. These are exactly the edge-locking orders: reversing a node exchanges its child subtrees, so it cannot fix any previously locked descendant. The group has order 2^b, so the programming capacity saturates the group bound. The number of orders is b!/product_(v internal)|subtree_internal(v)|, by recursively interleaving the two child orders after the root. At height two this gives the exact two schedules above. The abstract action does not assert that a universally pinnable tournament support realizes every height.

## Archive draws

- [Wreath symmetry atlas](https://github.com/eliottcassidy2000/math/commit/375c0281f1afdf2521300f06c0559dc411a25a71): the outer operation can permute two local controls instead of commuting with them.
- [Transform algebra and compression](https://github.com/eliottcassidy2000/math/commit/3214822dafa0541333d2b9e11226aa2e50a62edd): keep the order of the composition when previously read coordinates are locked.
- [Staircase hook recursion](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): count schedules by interleaving subtrees rather than independent factorial choices.
