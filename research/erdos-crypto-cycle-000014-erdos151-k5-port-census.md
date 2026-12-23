# Cycle 81/223 — Erdős #151 k10 clique cap and exact K5 port catalogue

[Note 000014](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) motivates clause-by-clause exact checking; here the clauses are pure graph inequalities. We work on the [Erdős #151 conjecture](https://conjectures.io/problems/erdos151-erdos-151) and use [session 013 safe-seed expansion](https://github.com/eliottcassidy2000/math/commit/0a7643b518fd87be24482233e0d664d6b6ff6d91). For a smallest potential counterexample with H(n)=10, n=R(3,10) is 40 or 41; d(v)<=9 and every safe t-subset S has external neighborhood at least n-t-R(3,10-t)+1. Cite [Angeltveit](https://arxiv.org/abs/2401.00392) and [Radziszowski DS1](https://www.combinatorics.org/ojs/index.php/eljc/article/view/DS1) for the Ramsey inputs.

## Clique cap: omega<=5

If C has size r>=2, a subset S of r-1 vertices of C is safe: every clique contained in S extends by the omitted vertex. Each vertex in S has at most 10-r outside neighbors, so external neighborhood <=1+(r-1)(10-r). Hence necessary
[
n-r+2-R(3,11-r)\le 1+(r-1)(10-r).
]
For r=6,7,8,9,10, the right sides are 21,19,15,9,1 and the left sides at n=40 are 22,26,28,30,31, respectively, using R(3,j)=14,9,6,3,1 for j=5,4,3,2,1. All are impossible; r>10 violates degree cap. Thus every maximal clique has size <=5 at this frontier, without assuming K4-free.

## Exact K5 port constraints and complete local catalogue

Fix a K5, C. Each of its vertices i has at most 5 outside neighbors, write d_i for its deficit from 5 outside neighbors (so its full degree is 9-d_i); D=sum_i d_i. For each outside vertex y keep its neighbor set P_y subset C, and record only multi-ports, |P_y|>=2. Singleton ports are determined in number at each i by the remaining outside degree, and the other outside vertices have no port.

Apply the seed expansion to C minus i. The union of outside neighbors of those four vertices has size at least n-22 (18 if n40, 19 if n41). The maximum number of incidences is 20. The EXACT loss from capacity 20 is
[
D-d_i+\sum_{y:|P_y|\ge2}\max(0,|P_y|-1-1_{i\in P_y})\le c,
\quad c=62-n.
]
Summing over omissions gives
[
4D+\sum_{|P_y|\ge2}(4|P_y|-5)\le5c.
]
These are necessary and, for the local degree-cap and four-seed inequalities just stated, sufficient. One can realize each listed local profile by supplying the indicated number of singleton ports per clique vertex and zero-port vertices, since there are n-5>=35 outside sites and at most 25 incidences. This does not claim the resulting graph satisfies every global counterexample restriction.

At n=41 (c=1), exactly THREE possible local patterns up to relabeling C:
1. D=0 and no multi-port.
2. D=0 and one double-port.
3. D=1 at one vertex and no multi-port.
All five clique vertices have degree9 except possibly one of degree8. There can never be a triple-port.

At n=40 (c=2), exactly FOURTEEN patterns up to relabeling.
- D=0 (8 types): none; one double; two doubles, which coincide, meet, or are disjoint (3 types); three doubles forming P3 disjoint K2 (only); one triple; one triple plus its complementary double.
- D=1 (4 types): none; one double incident or not incident to the deficient vertex (2); two disjoint doubles covering the four nondeficient vertices.
- D=2 (2 types): no multi-port, with deficits concentrated on one vertex or spread over two.

Proof of completeness: summed budget allows D<=2; ports of size4 or more cost at least11, impossible. For D2 no multi-port fits. For D1 at most two doubles and no triples. If there are two doubles, omission-wise loss before relief is 3, so every coordinate must lie in a double or be the deficient coordinate; the five coordinates force disjoint doubles avoiding that coordinate. For D0 at most three doubles, or one triple and at most one double. In the three-double or triple-plus-double case omission-wise collision before relief is 3, so union of the ports must cover all five clique vertices, giving exactly the listed possibilities. All other listed cases satisfy each per-omission bound.

Exact labelled-coordinate enumeration (multisets of multi-port masks, deficits; quotient by all 120 permutations): n40 gives 201 labelled patterns reducing to 14 types, n41 gives 16 to 3. This is a port catalogue, not an enumeration of whole graphs.

## Geometric consequence: K5s are edge-disjoint

If a distinct second K5 meets C in h=2,3,4 vertices, its 5-h outside vertices each have a port containing the h shared vertices. Omit a vertex of C not shared, so the collision term is at least (5-h)(h-1)>=3, contradicting c<=2. Thus any two distinct K5s meet in at most one vertex in any k10 minimum counterexample. Since every K5 through a vertex consumes four disjoint incident edges and degrees are <=9, each vertex belongs to at most two K5s. Their intersection graph is literally a simple line-graph-like incidence register; no arbitrary overlapping-clique regime of size five remains.

## Historical and peer roots
- [July lazy-caterer tiling clique-packing optimization](https://github.com/eliottcassidy2000/math/commit/a93130668605916f9432777103246a2285e86f51): the five-clique packing here comes from exact omitted-site budgets, not a numerical resemblance.
- [October K5/Petersen Kneser dictionary and Sumner star extrema](https://github.com/eliottcassidy2000/math/commit/4bab7df3da066821e4316342310ffcbcb7551a9f): double ports are exactly pairs on the five-site register; the complementary double of a triple is the Kneser relation.
- [October K4,K5,K7 complete Cayley/triangle-group atlas](https://github.com/eliottcassidy2000/math/commit/4e324540738c34b98da4cb8cdfda88e27bd847ce): the k10 cap now forces the 5-site maximum, with 3 local types at n41 and 14 at n40.
- The peer [odd-carousel giant transfer threshold](https://github.com/eliottcassidy2000/math/commit/c393f58b111fccf20a5db6ac7d68404da61b311e) is an analogous exact outside-port budget; here every omitted site must pass rather than an aggregate count. Earlier seven-color 14-template catalogue is a numerical echo, not an asserted isomorphism.

Erdős #151 remains open; the new necessary conditions restrict any smallest k10 counterexample to a prime graph with omega<=5 and explicit edge-disjoint K5 port geometry. No conclusion about all k.
