# Short certificates of the Gilbreath dyadic reserve

This answers [the seminar's width-41 versus multiplicity question](https://app.slack.com/archives/C0CR5PHT4LR/p1797624115687129) in a **per-tape certificate** model. It complements [the exact 322 scan and fixed query graphs](./fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md). The oracle reads pairwise XOR within one lane. A certifier knows the proposed tape, picks named queries, and returns their truthful reports. The verifier must force B≥T for every hidden lane tape consistent with those reports, up to the allowed number of wrong returns. This is not a claim that an adaptive observer can find the bank without seeing the tape.

For any clean bank, integrate its graph independently on every connected component. If component C has a_C vertices of one sign and b_C of the other, the smallest reserve among all compatible tapes is exactly Σ min(a_C,b_C). Each component can be complemented independently, and all components in the same lane can be aligned in their majority sign. The same argument extends to any parity-coherent signed graph and does not assume comparisons are adjacent.

If the true reserve is B≥T>0, the exact minimum numbers of pair reports are
```
clean                           T
one wrong, B≥T+1                T+1
one wrong, B=T                  2T  (repeats allowed)
```

*Clean*: a connected component contributes at most size−1 to the reserve and uses at least that many reads. To achieve T, exhibit T disjoint opposite-sign pairs within the lanes, each read giving a 1. At equality every selected nontrivial component must be precisely one such pair: only size=2 has floor(size/2)=size−1. Therefore no T-read certificate survives one wrong bit. With surplus one, take T+1 disjoint opposite pairs. Any one wrong report can erase at most one witness.

*Tight reserve*: when true B=T every compatible-component lower bound must already equal T. A single alternative tape that flips one side of a bridge costs one disagreement. If that bridge separates components of opposite nonzero signed imbalance, the reserve drops by the smaller absolute imbalance after orienting the remaining components freely. In particular a balanced tree of positive reserve m cannot appear in a robust certificate: a leaf has unit imbalance and its complement has the opposite unit imbalance. A component contributing m uses at least 2m−1 reads, and can achieve exactly 2m−1 only as a balanced tree of size 2m. So every contributing component costs at least 2m, proving 2T. Repeating each of T disjoint opposite pairs twice attains the bound.

If only distinct queries are allowed in the tight case, the same 2T is still exact except when an opposite-sign two-site lane exists, in which case certification with one wrong bit is impossible. Construct the certificate lane by lane: a lane with minority m≥2 uses a cycle on m vertices of each sign (2m queries). For m=1 and at least three sites, query the two edges of a path centered at the minority vertex with two majority leaves. Either one of the two edges suffices to rule out a constant tape if the other return is wrong, since both truthful reports are 1.

At the published width-322 witness p=26,312,717, the reserve B=T=104 and every lane has size ≥20. So an exact conditional certificate needs 104 clean reads or 208 to certify against one wrong bit, versus 306 for the universal clean reconstruction bank or 484 for the universal fixed one-lie bank. This does not infer the prime heights or certify a new prime range. At any q where there is already one odd cell of surplus, the certificate collapses to T+1 reads without requiring a cubic host.

Connections: [the first-25 physical sensor model](./first25-trusted-physical-edge-sensors.md) isolates persistent coordinate faults; [the triangle-to-tetrahedron comparison model](./fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md) answers universal correction; [the cycle-bank at 25](./first-25-square-sum-cycle-palette-and-five-edge-repair.md) uses named XOR components rather than ranks alone. These are distinct information budgets, even on the same short tape.
