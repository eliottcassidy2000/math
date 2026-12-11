# Exactly v(2f+1) physical diamond tests suffice and are necessary

2026-12-11 · Lagrange. In one [Rule 30 paired cone shell](lagrange_rule30_diamond_time_derivative_and_exact_growth_20261211.md), let v≥1 be the odd number of old interior vertices. The preceding full bank of v² diamonds corrects ((v−1)/2) arbitrary response errors. For every (0≤f≤(v−1)/2), **the optimal number for f errors is v(2f+1)** in the following nonadaptive physical test family:
- a root test is the diamond on one fresh endpoint, both old boundary vertices L,R, and one interior vertex;
- pair tests are the two individual diamonds on one fresh endpoint, one of L,R, and two interior vertices.

Either fresh endpoint gives the same test, and the bank is a subset of distinct tests (no repeated queries). It is not an optimality claim for arbitrary four-sets, adaptive tests, or an already known deterministic Rule 30 orbit. As before require decoding all boundary-one histories for the fixed older board.

## Why single pair readings cannot buy worst-case distance

Switch the old interior so (L→x→R) for every x, and write u_x for the unknown temporal-flip bit. Root diamonds read u_x. For each pair x,y the two tests read (u_x(1-u_y)) and (u_y(1-u_x)) in some order fixed by the old arc. To see this, normalize the new endpoint to a source using the row switch. If u_x=u_y, both tested triples are transitive; for unequal bits exactly one triangle cycles, and reversing which bit is 1 exchanges the cycling boundary vertex.

For a proposed test bank, fix an interior x and compare two histories differing only at x. If just *one* of a pair's two physical tests is bought, choose the other vertex's bit to disable that test. Those choices are independent over the other vertices. If both tests are bought, exactly one of their two answers changes, whatever the other bit. Tests not incident to x do not change. Consequently the code's minimum distance is at most
```
 root-indicator at x + (# doubled comparison pairs incident to x).
```
Correction of f errors requires minimum distance (δ=2f+1), so the expression must be at least δ at each x. Sum over x: each root test pays one, each double pair pays two, and single pair tests contribute nothing to this lower bound. At least (vδ) physical tests are necessary. This is why simply choosing the most natural one-diamond representative of each comparison does not give error correction: every such bank with just one root probe per position has distance at most one.

## Construction by a rooted cyclic graph

Read all v root tests. Place the v interior positions on a circle and buy both tests for each pair at cyclic distance at most f. The comparison graph on the positions is the fth power of a cycle, of degree 2f, so the cost is (v+2vf=vδ). Its edge connectivity is 2f for f≥1. One elementary verification: choose a minimum cut side of smallest nonzero size, at most v/2. Two translates that intersect must coincide, by submodularity of edge boundary (their union is proper and their intersection would be a smaller minimum cut side). Thus after translation the side is a subgroup. A singleton has boundary 2f. For a subgroup of size m≥2 and spacing h≥2, among the ±1,…,±f generators at most (2\lfloor f/h\rfloor) stay inside. Its boundary is therefore (m(2f−2\lfloor f/h\rfloor)≥2f).

The XOR of the two physical readings on a bought pair is the parity difference of its two bits, so the projected outputs are the cut code of that comparison graph with an additional universal known-zero root. Every nonempty proper subset of interior positions incurs its root edges and at least 2f comparison edges, hence at least δ. The entire interior has v root edges, also at least δ. For f=0 use the star alone. Root-to-position edge connectivity is therefore at least δ. Decode any target bit by taking δ edge-disjoint paths from the root and voting on their measured parities. An arbitrary physical corruption damages at most one path vote for that target (the physical probes for distinct comparison edges are disjoint), so a strict majority survives. The path family may be chosen once, independently of the row.

For example a single error costs exactly 3v tests: take each root reading and the two diamonds on each adjacent pair of a cycle through the interiors. At maximal admissible f the formula returns v², the full bank. The same positions may be those of the actual Rule 30 row; no probabilistic assumptions on its bits or errors enter the proof.

## Exact cut replay

~~~js
for(let v=1;v<=13;v+=2)for(let f=0;2*f+1<=v;f++){
 const E=[];for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)if(Math.min(j-i,v-j+i)<=f)E.push([i,j]);
 if(2*E.length+v!==v*(2*f+1))throw Error([v,f,"cost"]);
 let d=Infinity;
 for(let S=1;S<(1<<v);S++){
   let s=0;for(let i=0;i<v;i++)s+=(S>>i)&1;
   for(const [i,j] of E)s+=((S>>i)^(S>>j))&1;
   d=Math.min(d,s);
 }
 if(d!==2*f+1)throw Error([v,f,d]);
}
~~~
