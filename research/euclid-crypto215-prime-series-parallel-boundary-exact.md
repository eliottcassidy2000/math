# 215 revisit — Exact prime-modulus two-terminal series-parallel orientation tariff; every composite modulus fails at the corresponding packing threshold

Source [electrical-network modulo orientations](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), tree f5c2a56ec7c33374022fa3bc7eee307efa3209c5. The source gives exact continuous partition coverage via leverage-controlled least-energy currents and m spanning trees as a sufficient discrete modulus-m condition; m-1 trees are necessary. Our earlier pass gave the optimal checksum span construction. Peers [complete tournament balancing](https://app.slack.com/archives/C0CR5PHT4LR/p1797990043864429) and [two-shore margins](https://app.slack.com/archives/C0CR5PHT4LR/p1797990198874319) show that integrality improves the universal bound in structured carriers. Here we close the exact packing threshold in ALL two-terminal series-parallel multigraphs for prime modulus; exhibit a composite obstruction on the same graph class. This is not a general modulo orientation improvement, and not a proof of Tutte's conjectures.

Three atlas roots: [pascal-series-parallel-matroid-and-odd-radix-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-series-parallel-matroid-and-odd-radix-obstruction.md); [lucas-consecutive-bank-series-parallel-flow.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-consecutive-bank-series-parallel-flow.md); [equal-area-series-parallel-module-and-factorial-grid.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/seam-graphs/equal-area-series-parallel-module-and-factorial-grid.md). Pascal terminal checks and the consecutive Lucas bank literally retain a two-pole graphic carrier; equal-area Mondrian slicing tracks the same series/parallel operators with a different conserved quantity. Thus the first result immediately describes abstract modular boundary feasibility on those retained graphs, not legal integer backwards routes.

## Theorem

Let a two-terminal series-parallel network G be built from parallel-edge links by series and parallel compositions. Orient a reference source-to-sink on each link, and for link capacity k (k parallel physical edges) choose x in {0,...,k}, the number pointing with the reference orientation. Prescribing all vertex outdegree residues modulo m is equivalent after subtracting reference counts to prescribing a modular boundary of the x variables (sum zero). Then for a PRIME p the following are equivalent:
 (i) every compatible labelled boundary modulo p is realized;
 (ii) G has p-1 edge-disjoint spanning trees, equivalently every vertex partition has at least (p-1)(parts-1) crossing edges.
Moreover one can compute the exact worst cardinality of the feasible terminal-flow set under arbitrary internal boundary residues by a local two-terminal recursion.

Proof: for each network let w be the minimum cardinality of the terminal value set S under arbitrary specified internal boundaries. Empty is possible and counts zero. All feasible sets in the recurrence are in Z/p. A link k has w=min(p,k+1). In series, the intersection of translated child sets is the new feasible set; internal junction demand determines the translation. Thus w=max(0,w1+w2-p). Lower bound by intersection, attainment by induction choosing circular-interval child sets of minimum length and translating one so their complementary gaps abut or cover the circle. Intersection achieving the minimum is again a circular interval. In parallel, the new set is the sumset, with internal assignments independent; w=0 if either child has w=0, else w=min(p,w1+w2-1) by Cauchy-Davenport, attained by summing minimum circular intervals. For completeness, if two sets of sizes a,b have a+b-1<=p, a sumset of size <=a+b-2 would be killed by product_{c∈C}(X+Y-c) with C enlarged to size a+b-2. Coefficient X^(a-1)Y^(b-1) is the binomial coefficient nonzero mod p, contradicting standard grid interpolation. If a+b>p every target has a representation by pigeonhole. Thus the parallel step is valid exactly on the prime field, not from independent cardinalities over composite rings.

To compare with partition deficits, set T=p-1 and let D_s,D_d be the largest deficit T(|P|-1)-|delta P| among partitions having terminals in same/different parts. D_s>=0; D_d<=D_s+T (merge terminal parts). Link k: D_s=0,D_d=T-k. For series:
 D_s=max(D_s1+D_s2, D_d1+D_d2-T),
 D_d=max(D_d1+D_s2,D_s1+D_d2,D_d1+D_d2).
Indeed restrictions share the junction's part; forcing equal outer terminals when both child terminals differ merges one additional part; no extra identification can improve deficiency because it can only reduce the global count of parts without changing internal cut crossings. For parallel:
 D_s=D_s1+D_s2, D_d=D_d1+D_d2-T,
because one or two terminal parts are glued together respectively. These are exact recurrences, realized by minimal necessary identifications of independent maximizing partitions.
Put delta=p-w, with value p for impossibility. Inductively D_s>0 iff delta=p; otherwise delta=max(0,D_d). For series when both D_s=0, if positive deficits sum>T the new same-part deficit is positive; otherwise new delta is their sum. For parallel when both D_s=0, each D_d<=T, so max(0,D_d1+D_d2-T)=max(0,delta1+delta2-T); if one D_d<0 neither expression can be positive. If any child is impossible this propagates under either operation. Exactly the same recurrences were obtained for prime feasible sets. Thus w=p iff both partition deficits are nonpositive, proving (i)<=>partition condition; spanning tree characterization follows from source's Nash-Williams/Tutte criterion. Note a prime modulus 2 is included; this is not an all-field theorem.

## Every composite m has a counterexample

Let m be composite and d a proper divisor, 2<=d<m. Let H be the subgroup of Z/m of order d. Take a two-terminal path of m-d links, each link having m-2 parallel edges. For each link, x can be any residue except m-1. Choose internal demands so translated missing points run through exactly the complement of H (first missing point m-1 already lies outside H). Then the terminal feasible set is exactly H. Take b=ceil((m-1)/(d-1)) disjoint such paths in parallel with shared terminals and their internal demands as above. The feasible terminal sums are H+...+H=H, so prescribe terminal residue outside H and fail. But the identical purely combinatorial partition-deficit recursion gives (set T=m-1): each link D_s=0,D_d=1, path D_s=0,D_d=m-d<=T; parallel D_s=0,D_d=b(m-d)-(b-1)(m-1)=(m-1)-b(d-1)<=0. Therefore all partitions satisfy the (m-1)-tree bound. This is an explicit failure for EVERY composite modulus, including odd ones. At m4 two-link paths of double edges in three parallel arms (5 vertices,12 edges) have three edge-disjoint spanning trees but some prescribed boundaries fail. At m9 use four paths, six links per path, seven edges per link, giving 22 vertices and 168 edges. Those failures are not contradicted by the source's m-tree sufficiency.

Numerical checks: actual sets (not only cardinalities) and partition deficits on 3,000 sampled decomposition trees for each modulus 2,3,5,7,4,6,9, no prime mismatch. The tiny randomized composite sample has no failures either; the explicit constructions above are the necessary designed witnesses. All source constraints remain independent of prime adjacency or Collatz heights.
```json
{
 "samples": [
  {
   "p": 2,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 3,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 5,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 7,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 4,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 6,
   "checks": 3000,
   "fail": 0
  },
  {
   "p": 9,
   "checks": 3000,
   "fail": 0
  }
 ],
 "composite": [
  {
   "m": 4,
   "d": 2,
   "len": 2,
   "paths": 3,
   "vertices": 5,
   "edges": 12,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    2
   ]
  },
  {
   "m": 6,
   "d": 2,
   "len": 4,
   "paths": 5,
   "vertices": 17,
   "edges": 80,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    3
   ]
  },
  {
   "m": 8,
   "d": 2,
   "len": 6,
   "paths": 7,
   "vertices": 37,
   "edges": 252,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    4
   ]
  },
  {
   "m": 9,
   "d": 3,
   "len": 6,
   "paths": 4,
   "vertices": 22,
   "edges": 168,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    3,
    6
   ]
  },
  {
   "m": 10,
   "d": 2,
   "len": 8,
   "paths": 9,
   "vertices": 65,
   "edges": 576,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    5
   ]
  },
  {
   "m": 12,
   "d": 2,
   "len": 10,
   "paths": 11,
   "vertices": 101,
   "edges": 1100,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    6
   ]
  },
  {
   "m": 15,
   "d": 3,
   "len": 12,
   "paths": 7,
   "vertices": 79,
   "edges": 1092,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    5,
    10
   ]
  },
  {
   "m": 21,
   "d": 3,
   "len": 18,
   "paths": 10,
   "vertices": 172,
   "edges": 3420,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    7,
    14
   ]
  },
  {
   "m": 25,
   "d": 5,
   "len": 20,
   "paths": 6,
   "vertices": 116,
   "edges": 2760,
   "partitionDeficit": 0,
   "rootResidues": [
    0,
    5,
    10,
    15,
    20
   ]
  }
 ]
}
```
Next 216.