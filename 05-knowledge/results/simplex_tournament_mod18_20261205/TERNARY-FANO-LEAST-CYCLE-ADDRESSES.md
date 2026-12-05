# Constructive ternary tournament charts and least correction addresses

Extends [the pentagon gain tower](PENTAGON-HIDDEN-GAIN-TOWER.md) and [the four-vertex/chess transition](CHESS39-TETRAHEDRAL-TRANSITION.md). There are three different notions of address here: a labelled chart address, a least occupied support of a hidden collection, and a least numeric address for a single-arc witness in a fixed convention.

## 1. The seven charts are a Fano-indexed gluing instruction

Start with a named core Q and three absent vertices a,b,c. Choose their three comparison rows against Q, then their three mutual arc bits. This uses exactly 3|Q|+3 new bits, and every marked extension is obtained once. An equivalent constructive specification uses the three pair panels Q+ab, Q+ac, Q+bc, provided their overlapping one-port panels agree (and shares the core Q). Their union covers every edge. Thus coherent **labelled full** panels glue uniquely; seven scalar path counts are a projection of that data, not an equivalent specification.

Index the seven proper panels by the nonzero 3-bit masks of absent ports. The masks are the points of the Fano plane; a line is {u,v,u XOR v}. In particular {a,b,ab}, {a,c,ac}, {b,c,bc} are the addresses for the three first overlaps. The two other types of lines are {ab,ac,bc} and {a,bc,abc}, {b,ac,abc}, {c,ab,abc}. The signs in inclusion–exclusion are + on odd-weight masks and − on nonzero even-weight masks, not invariant under arbitrary Fano collineations. Chart intersection uses OR in the missing masks, not XOR in general. The full chart is the omitted zero vector.

For the scalar problem, use the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569): H is the sum of 2^r over all collections of r vertex-disjoint directed odd cycles of length at least 3, with the unused vertices taken as singletons. Each collection covering exactly the marked subset J appears on just the panels whose deleted masks avoid J. Hence inclusion–exclusion counts each collection once except the ones covering all three marks. The seven scalar panels determine all seven proper mark-support sums by Boolean Möbius inversion, but do not determine the eighth.

## 2. A constructive branching rule, not repeated deletion

For the missing correction, start with three uncovered marks. Pick the cycle containing the least uncovered mark. Branch according to whether this cycle claims 3, 2, or 1 of the currently uncovered marks. On that branch choose the other marks, the unmarked footprint, and a directed odd ordering (rotate the cycle to its least labelled vertex to remove duplicate encodings). Keep the occupied footprint in the state so later cycles are disjoint. When no marks remain, finish with any unmarked collection on the free vertices. Give each chosen directed cycle two tags. The path through this search tree, together with the tags, gives each weighted object exactly once. Branching into actual cycles is a subsidiary choice, not limited to three physical children.

The partitions of the marks between counted cycles are 3, 2+1, and 1+1+1, first possible at orders 3, 6, and 9. By total occupied size the first new correction types are triangle at 3, pentagon at 5, two triangles at 6, heptagon at 7, triangle plus pentagon at 8, and either three triangles or a nonagon at 9. There is no new support size 4. **Order 4 is already an observation failure**, because the triangle can be invisible to the seven proper scalar panels.

More generally, to realize a prescribed partition with r_i≥1 marked vertices in its i-th cycle, the minimum occupied size is the sum of the least odd integers at least max(3,r_i). This is attained by ordered-joining one board for each part, with that many vertices on a transitive spine and just its extreme arc reversed. Each block has one spanning cycle and all its cycles share the backward arc, so there is no second way to cover each whole block by disjoint cycles. More unmarked blocks may be appended, but are not necessary for legality.

## 3. The least single-flip witnesses in one address system

Mark 0,1,2, and restrict to flipping 01. Relative to the forward order, read backward-edge bits starting with the least significant bit, in lexicographic pair order (01,02,...,12,...). At each size require the seven scalar panels to agree, and require earlier correction types to agree. The table is the **first even mask** (01 initially forward) where the stated new sector changes. This is not a claim about canonical unlabeled masks, arbitrary flips, or an ordering relating different sizes.

| Order | Least mask | Other backward arcs | H before → after | Seven deletions in mask order 1..7 | Changing sector |
|---:|---:|---|---|---|---|
| 4 | 2 | 02 | 3 → 1 | 1,1,1,1,1,1,1 | marked triangle 1→0 |
| 5 | 40 | 04,13 | 15 → 13 | 3,5,1,5,1,3,1 | covering pentagons 3→2, triangle 0 |
| 6 | 2294 | 02,03,05,12,13,14,25 | 19 → 23 | 9,9,5,5,1,3,1 | covering triangle pairs 0→1, triangle 0 and pentagons 2 |
| 7 | 800 | 06,14,15 | 111 → 109 | 11,17,1,37,5,9,1 | heptagons 11→10, triangle 0, pentagons 7, triangle pairs 6 |

Here triangle pairs are unordered, and “covering” means all three marks occur in the union. The pentagons in order seven may use different five-sets; only their sum agrees. The contributions have weights 2,2,4,2 respectively. The witness at 6 answers a sharper question than whether two triangles *can occur*: adding that sector distinguishes two otherwise identical observations. The witness at 7 survives recording the two-triangle sector as well.

Replay these least masks without isomorphism tests:
```
for n,expected in [(4,2),(5,40),(6,2294),(7,800)]:
  for m in range(0,expected+1,2):
    for board in [m,m+1]:
      count paths on each required induced set by subset/last-vertex DP
      for each odd subset U of size >=3:
        count directed cycles on U by fixing its least vertex first
      L3 = number of cycles on {0,1,2}
      L5 = sum of cycle counts over five-sets containing all marks
      L33 = sum of C[A]*C[B] over unordered disjoint 3-sets whose union covers marks
      L7 = sum of cycle counts over seven-sets containing all marks
    test equality of the seven deletion counts and earlier L's
    if the new L differs: assert m==expected; break
```

## 4. Which addresses carry the hidden gain in the pentagon tower?

A finer answer recovers more than 2^k. In the original order-five pair, put X for the transitive module beating 2 and losing to 0,1,3,4. Fix an **exact** module subset J, j=|J|. An occupied module vertex must be in a cycle that exits through vertex 2, so there is at most one such cycle and exactly one contiguous module block in it. The transitive order inside that block is forced. With j>0, compress the whole block to X; its cycle has actual length equal to the compressed length plus j−1. Leave other cycles unchanged.

Count forward-01 minus reverse-01. Insist on occupying exactly the three marks, a chosen subset R of {3,4}, and J (all other vertices are singletons). The changing cycle collections are:

| Exact R | j=0 | j positive odd | j positive even |
|---|---|---|---|
| empty | none | none | none |
| {3} | none | lose (0 X 2 3 1) | none |
| {4} | none | gain (0 1 X 2 4) | none |
| {3,4} | gain (0 1 2 3 4) | gain (0 1 4)(2 3 X), lose (0 3 1)(2 4 X) | gain (0 1 X 2 3 4) |

For verification, every changing collection has a cycle through 01; list its allowed subsets and cyclic orderings, then use either the empty remainder or its complementary cycle. The table exhausts the at most six compressed vertices. Its positive-odd column shows *why* the mixed two-cycle correction can be invisible: two different marked packetings cancel, each with weight 4. The rows {3} and {4} also cancel in the scalar full board, but are separated by a single one-sided footprint probe.

Thus there is net weight +2 for each exact even J in the {3,4} sector, zero net odd weight there, and two opposite ±2 channels for each exact odd J in the {3}/{4} sectors. The scalar difference is 2 times the number of even subsets, giving 2^k for k≥1 and 2 for k=0. Equivalently the Newton coefficients in the number of module vertices are 1+(−1)^j. This count is not a heuristic binary analogy: toggling any designated module label gives an explicit odd/even pairing of addresses. For j>0 the first legal address of the *uncancelled full-core sector* uses two designated module vertices and has occupied size seven, but the odd channels can already be read at occupied size five by choosing exactly one of 3 or 4 and one module vertex. In the scalar full tower with k≥1, modulo 2^{k+1} is the first power of 2 detecting the difference; every odd modulus greater than 1 detects it.

## 5. A general address probe

Put a squarefree variable x_v on each **occupied** vertex and expand the odd-cycle collection generating function Z. In the ring x_v^2=0, products annihilate overlaps, and Z=exp(sum_C 2 product_{v in C} x_v), the sum over single directed odd cycles. Equivalently the coefficient of the exact support W is the subset finite difference sum_{U contained in W} (−1)^{|W−U|} H(T[U]), with H(empty)=1. Two views separate least support from multiplicity: the coefficients of Z report weighted collections, and log Z isolates single odd cycles. The top-mark, least-support search can therefore try supports in size order, then use log or keep an explicit extra variable per component to decide whether the address belongs to a long cycle or to a multi-cycle handoff. This is a constructive recursive witness selector for specified boards, not a proof that an inverse path-count problem has a board at every desired height.
