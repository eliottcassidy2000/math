# Ten triangle masks: nine-wise independence, an involution detector, and the Petersen dual

Extension of [Heraclitus's two-mask holonomy correlation](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) and [the existing hemi-dodecahedral Petersen face banks](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/research/m05-petersen-two-pentagon-boundaries-tournament-holonomy.md). This is an exact finite relational construction, not a prime-adjacency or arithmetic descent theorem.

## General closed-surface law

Let a connected closed surface have a regular polygonal cellulation with V vertices, E edges, F faces, every edge incident to two distinct faces, and connected dual graph. Put independent uniform labels from a finite group G of order n on oriented edges, with reverse labels inverse. Use the left regular palette G. On each face the normalized compatible-color count is the indicator that its boundary product is identity (all external isolated-vertex factors are deterministic). Call those F indicators X_i.

Every proper subfamily is mutually independent Bernoulli(1/n). To prove it, choose a face outside the subfamily and traverse a dual spanning tree outward. Order the selected faces in that traversal order, treating unselected faces as already removed. Each chosen face shares an edge with a previously removed face, hence that edge occurs in no later selected face. For any specified successes and failures, integrate labels in that order: conditional on all other labels, the boundary word is a bijection in the chosen edge, so success and failure factors are 1/n and 1−1/n. Equivalently, each proper subset of equations admits a sequence of free-edge eliminations.

For the full set, gauge the edges of a spanning tree to identity (uniformly and preserving all tests). The E−V+1 remaining labels specify a homomorphism from the graph free group. All face checks pass iff this homomorphism factors through pi_1(M). Thus
```
P(all pass)= #Hom(pi_1(M),G) / n^(E−V+1).
Delta = P(all pass)−n^(−F).
```
The entire joint law follows, not just the all-pass probability: for exactly a specified set S of passing faces and all other faces failing,
```
P(pattern S) = n^(−|S|)(1−1/n)^(F−|S|) + (−1)^(F−|S|) Delta.
TV distance to independent labels = 2^(F−1) |Delta|.
```
This is inclusion-exclusion; the all-face moment is the sole discrepancy. For a sphere Hom has size 1, for a torus Hom counts commuting ordered pairs, and for RP² Hom counts the elements x with x²=1. The proper subfamily law uses no commutativity.

## Explicit six-vertex tournament carrier

The six vertices of the dual of either existing Petersen pentagon bank give K6. A specific triangulation of RP² on this carrier has faces
```
123 124 135 146 156 236 245 256 345 346
```
Each of the 15 edges occurs twice; the six vertex links are five-cycles. Its Euler characteristic is 6−15+10=1. No topology classification is needed for the count: root-normalize at vertex 1. Write g_ij for remaining directed edge labels with i<j. Flat faces at the root force
```
g23=g24=g35=g46=g56=1.
```
The last five faces read g36=g26, g45=g25, g25=g26, g34 g45=1, g34=g36. Thus exactly one common element x remains and x²=1. If I(G) counts x²=1 including identity, the ten-face enhancement is exactly I(G), and
```
P(all ten pass) = I(G)/n^10,
Delta = (I(G)−1)/n^10.
```
All nine-wise marginals are therefore independent, but the ten-way law is independent iff G has odd order (by Cauchy's theorem). With cyclic palette C_m, I(G)=gcd(2,m); with S3, I(G)=4. For C2, the ten *relative* triangle holonomy bits of a uniform labeled tournament on six vertices (edge reversals relative to any fixed orientation) are uniform on the even-parity code of length ten. Every nine are uniform; the tenth is their XOR. The duality is literal but the old five-vertex tournament-induced Petersen edge labels are correlated and are NOT independent group labels. In that earlier chart the twelve face reads collapse to one bit, not the law above.

## Replay

Exhaustive enumeration of the ten post-root chord coordinates for m=2,3,4 checked all 1024 pattern counts in each case. At each vector, a face succeeds when g_ab+g_bc−g_ac is zero modulo m. For a specified passing set S the exact integer number of vectors is
```
(m−1)^(10−|S|) + (−1)^(10−|S|)(gcd(2,m)−1).
```
The all-pass counts were 2,1,2; zero mismatching bins. The symbolic group calculation also covers nonabelian palettes without enumerating them.

## Transfer

A pairwise forest-overlap criterion cannot control a shared higher-dimensional circuit. Here every pair of triangle masks intersects in at most one edge and every nine are independent, yet the full joint test detects 2-torsion. Refining a cellulation changes F and the statistical rarity, not the gauge-invariant group of residual representations. This gives a precise test for a reconstruction design: compare the presentation of all overlap loops with the intended global relation, rather than adding only pairwise moments. It is not a construction of absolute shtuka, nor a prime theorem.
