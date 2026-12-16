# Mod-five eigenwords on a degree-57 Moore graph need at least 90 sites

**Conditional on a degree-57 Moore graph existing**, let A be its adjacency matrix and let f be a nonzero vector over F₅ with Af=2f. Then |supp f|≥90. There is a rigid equality case: up to multiplying by a nonzero scalar, exactly 45 coordinates are +1, exactly 45 are −1, and the two signs each induce a union of cycles with no edges between them. Among the other vertices there must be exactly 2,025 with two support neighbors, 180 with five, and 955 with none. In particular no three-neighbor packet can occur at equality. This is a test for a candidate modular eigenword, not a nonexistence proof for the graph or for equality.

The transfer is to retain opposite labels and exact zero-sum packets before summing: compare [Gilbreath's named XOR endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/staggered-endpoint-parity-vs-fixed-width-overlap.md), [the finite height shadow versus a genuine lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/absolute-shtuka/conductor-shadow-versus-subfield.md), and [the metagraph perspective ladder](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/a000568_k_depth_perspective_ladder_codex_s211.out). The first two suggest preserving the named comparison; the last distinguishes a compressed read from all extensions. None is a reduction of Moore existence.

## Weighted pair ledger

Set S=supp f, s=|S|, and give each unordered pair of *nonzero* values weight 1/2 if equal, 2 if opposite, 5/4 if they have different classes modulo sign. A zero-sum multiset of q nonzero values has total pair weight at least q. For q≥5 this follows from binom(q,2)/2≥q, with equality only at q=5 and all values equal. For q=2 the pair is opposite. At q=3 there can be no opposite pair, and the only zero-sum patterns have two identical values and one in the other class modulo sign: their weight is 3. For q=4, if both classes occur, there are at least three cross-class pairs, giving weight at least 3·(5/4)+3·(1/2)>4. If there is just one class, zero sum requires two of each sign and the weight is 9. q=1 cannot occur.

Let s₁,s₂ denote the sizes of the two sign classes. Within a class of size m the total pair weight is (1/2)binom(m,2)+(3/2)(number of opposite pairs), at most (5/8)m²−m/4. Adding the cross-class contribution gives a total of at most (5/8)s²−s/4, with equality only if each class splits equally between its two signs.

Write d(v) for the degree of v in S and e for the internal edge count. Diameter two and girth five imply that each pair in S is either adjacent or has a unique common neighbor, never both. The pairs used at outside vertices therefore omit the e adjacent pairs and the Σ binom(d(v),2) pairs with an inside common neighbor, all of weight ≥1/2. Every outside vertex sees zero sum, so summing its packet bound gives
```
57s − 2e ≤ (5/8)s² − s/4 − (1/2)[e + Σ binom(d(v),2)].
```
Equivalently 57s≤(5/8)s²−s/4+Σ d(v)(4−d(v))/4. The last summand is at most 1, with equality only at d(v)=2. This gives s≥90 exactly.

## Equality

At s=90 each internal degree is two, and every internal edge has equal endpoint labels (its excluded pair attains weight 1/2). Thus the induced cycles are monochromatic. For every represented class modulo sign, fix one of its values a, occurring x times, and let y be the number of occurrences of each sign in the other class. We have x+y=45. Choose a vertex v of value a. Every cross-class pair involving v meets at an outside vertex, necessarily a three-packet. Their counts give u+2w=2y, where u is the number of three-packets in which v belongs to the repeated value and w is the number in which its value occurs once. Among the x−1 other a-vertices exactly four are at distance one or two along v's cycle (girth at least five). Counting the same-a pairs at outside vertices gives u+4t=x−5, with t the number of five-packets through v. It follows that x is odd. If both classes were represented then x and y would both be odd, contradicting x+y=45. Hence there is only one class, and after global scaling there are 45 sites of each of +1 and −1.

Each of the 45² cross-sign pairs has a different two-packet. Each sign has 45·40/2 eligible same-sign pairs, grouped into five-packets using ten pairs each, giving 90 such packets per sign. There are 3250 total vertices, which leaves 955 zero-packets.

An exact integral read survives in the equality case. Take the integer lift f with values 0,±1, let g be ±1 on the five-packets according to their sign and 0 elsewhere, and apply A²+A=56I+J. Then
```
Af=2f+5g,    Ag=10f−3g.
```
In particular each positive five-packet has three more negative than positive five-packet neighbors, and vice versa. This supplies a further named-graph test for the equality layout. It is a constraint on an equality word, not a claim that such a word or graph exists.
