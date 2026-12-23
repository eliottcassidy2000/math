# Exact positive-panel exchange barrier: flags are trapped one deletion below

Extends [Gauss's 9-to-11 minimum exchange distance8](https://github.com/eliottcassidy2000/math/commit/bb94ba329394a7040dbe81fd4e22abb6868824f6) and [general finite-field flag inverse](https://github.com/eliottcassidy2000/math/commit/a59b39201a14d225211bb2271acf6015ebaf9173). Not only is replacement necessary; every route through the PSD chart metagraph starting at a flag panel of size f=2q²+1 and escaping its P⊂H frame must drop to size <=f-2, regardless of path length. At q2 the actual 9→11 optimal eight-edit paths attain valley EXACTLY7, with rank at least7 throughout.

## All-q analytic one-deletion classification
Use double-star roots as in flag proof, N=2q²+2 vertices, central seam L, two shores. Removing one leaf chart isolates its leaf vertex and leaves a tree on N-1 vertices. Candidate outsider overlap equations on remaining component have minimal squared projection equal to sum of squared vertex potentials minus squared sum/(N-1); isolated unconstrained coordinate optimally zero. Before removal z=1 outsider potentials have exactly N/2 ones (both outsider types alpha=beta). After losing any leaf, remaining ones r=q² or q²+1, giving energy q²(q²+1)/(2q²+1)>2 for q>=2. If z=0 outsider with alpha=beta=q, potentials contain q ones, q minus ones, others zero. Dropping zero costs 2q unchanged; dropping ±1 gives energy 2q-1-1/(N-1)>2. Thus deleting a shore chart permits NO new outsider at all.

Removing central seam instead splits tree into two q²+1-vertex stars. Each shore's energy from k overlaps is k-k²/(q²+1). Outsider through P inside H has k=q² both shores: joint energy 2q²/(q²+1)<2, permitted (strictly). These are exactly the other seams L' with P⊂L'⊂H. Outsider outside H avoiding P has k=q on both, joint energy 2q-2q²/(q²+1)>2, forbidden. No other outsider types. Thus deleting seam allows exactly q replacement seams, each reconstructing a strict flag in SAME P,H.

Consider the graph of PSD panels of size >=f-1 with edges single-chart insert/delete. Starting at a flag, its component therefore consists EXACTLY of q+1 flags for the same P,H plus their size f-1 deletion panels. The seam-deleted panel is common to all; the 2q² leaf-deleted panels for each flag have no other extensions, so are distinct. Component size (q+1)(2q²+1)+1. No path staying at this height can reach a nonflag larger panel. At q2: 315 strict9 flags split into 105 disjoint components, each 3 flags and 25 size8 panels, total28 nodes per component. Thus every path to an 11-panel must hit size<=7, not just the optimal shortest path. This is a physical bottleneck of the marked chart metagraph, even allowing semidefinite intermediate states.

## Exact optimal path valley at q2
Fix flag bitmask399391 with planes enumerated lex triples x<y<x XOR y. Enumerate all 10640 size11 PSD panels via four full duality orbits and retain the160 with intersection6. For each, actions are 3 removals and5 additions, exactly8 single edits, so monotone orders over subsets of these8 actions suffice to evaluate all shortest paths. DP: for each action subset, construct current chart; evaluate PSD and rank by exact Schur elimination. If PSD, best retained minimum cardinality is min(current size,max predecessor value); analogously rank. Start value9, discard failed charts. Results:
{
  "stats": {
    "7:7:-1": 160
  },
  "by": {
    "1616910479": {
      "7:7:-1": 32
    },
    "8606744831": {
      "7:7:-1": 64
    },
    "12935266463": {
      "7:7:-1": 64
    }
  },
  "example": {
    "7:7:-1": {
      "target": "4303487231",
      "path": [
        18,
        11,
        32,
        12,
        23,
        7,
        6,
        5
      ]
    }
  },
  "states": 27059
}
All160 admit a shortest path whose minimum rank is7 (hence minimum size>=7). All have max possible valley size7 by analytic barrier; none has path staying at8. Example path recorded above (zero-based plane indices, toggle in order); 27,059 distinct intermediate charts tested. This proves joint min-size and min-rank optimum along shortest exchange routes, not merely a Hamming count. Scope: no claim this valley law persists for larger-q global maxima.

Roots: [marked Schur deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md), [projective seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md), [entropy Möbius positivity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/subspace-entropy-gram-mobius-positivity.md). Here the flag is a genuine connectivity obstruction, not just a failure of one greedy expansion.
