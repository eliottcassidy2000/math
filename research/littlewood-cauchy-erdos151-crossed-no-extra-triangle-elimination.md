# The fully crossed no-extra-edge high-triangle collar is excluded

**Proved restricted elimination from a vertex-minimum degree-nine selector obstruction (with exact finite inputs).** Not full degree nine, not every triangle collar, and not a solution to unrestricted Erdős #151.

Combine [the six-star regular-port and private-hub seam census](littlewood-erdos151-crossed-high-triangle-six-star-private-hub-collar.md) with [Cauchy's complementary private-hub fourth-star single-word theorem](cauchy-erdos151-crossed-triangle-private-hub-four-star-single-word.md). These use the same hypotheses: K4-free, degree cap nine, book cap four, the all-crossed high triangular collar, each high vertex having a private hub adjacent to all its four regular ports, and the exact full reduced link consisting of that four-edge star plus the four regular-to-opposite-extra edges. The conclusion here uses the FULL four such edges at each high vertex; the wider mixed-page and five-word collar types are not assumed covered. In a minimum obstruction any proper induced subgraph has a legal edge palette.

## Elimination

1. Delete the high triangle and all three doubly regular ports. The exact six-star test in the first note implies that if any of those three ports has two distinct projected assignments (or either pair of colors can be equal), the original graph can be reinserted. Thus all three ports have singleton unequal-pair banks in any outside coloring that defeats this strategy. A failure necessarily has the two cross incidences from each private hub to the opposite high-edge extras. This gives **seven named neighbors of every private hub z_i**, with the exact induced seven-site link described in Section 3 of that note. The deduction concerns actual physical adjacency, not the choice of outside coloring.
2. Test the four-page edge u_i z_i (central vertex and private hub). This is the literal 66-completion atlas in Section 3. Either the pair universally reinserts, contradicting minimality, or the physical z_i chart is one of the **eight** named completions that admit a paired-star failure. In each of those eight, the MINIMUM over EVERY frozen coloring of the size of the four-spoke feasible bank Q at z_i is **TWO**. The replay already printed min=2 for all eight rows; adding the explicit assertion below confirms it. This is a property of the link chart, not of the particular bad signings. There is no empty or singleton bank in those charts.
3. Now use a different deletion, namely the high triangle together with z_i. Cauchy's 1,024-interface theorem permits all words Q except at most one, whatever the frozen cross-edge colors. Since z_i is adjacent to neither other central vertex, its reduced exterior link here is exactly the one tested in step 2 after removing u_i. Hence its bank has >=2 words for ANY valid outside palette and at least one is allowed. The four-star extension succeeds. Contradiction.

The outside palettes in these three steps need not be the same: failure of a universal reinsertion at an earlier deletion forces a physical restriction on the host, and that restriction makes a DIFFERENT deletion universally reinsertable. Consequently the fully crossed, full-cross-edge, no-extra-extra collar cannot occur in a vertex-minimum obstruction. There is no need to chase the downstream pinned-theta layer for this subclass. This does not assert an arbitrary frozen three-star palette always extends; it specifically avoids that false statement.

## Replay addition

Use replay C in the previous note, with its original 66 legal completions and eight remaining charts. Tighten the concluding line to

```js
if(count!==66||bad!==8||surv.some(o=>o.min<2||
    o.types.join(",")!=="576"||o.A.slice(0,4).some(x=>pop(x)!==3)))
    throw Error("private hub audit");
```

All eight minima are exactly 2; the augmented replay passes. The complementary single-word test is Cauchy's standalone 1,024-case code. Thus the two finite tests dovetail on the same four named regular ports.

## Independent archive lenses

- [Two-apex bridge surgery](../05-knowledge/results/chanpak_target_ribbon_audit_20261116/TWO_APEX.md): one changed interface can release a whole conflict family; do not insist that the original deletion worked.
- [November seven-core incoming response](../05-knowledge/results/two_port_seven_core_20261103/INCOMING.md): a physical new child/guard can change the defect even when smaller scalar targets cannot. The different fourth-star operation is the needed escape here.
- [Apex-snark boundary compiler](../07-reflections/apex-snarks-boundary-compilers-across-frontiers-codex-20260825.md): a potentially empty tensor contraction is replaced by a two-word bank against a single forbidden word. This is a literal cardinality disjointness test on the named boundary, not an analogy to the global snark problem.

Next remains to treat the second five-word bank and the widened marked P3/C4 mixed-page triangular collars; also the genuinely remaining diamond/other four-page branches. No claim about those.
