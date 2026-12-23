# Three-residual dense-block gluing: every 17-face K6 block is removable at cap ten

Extend the [two-residual block theorem](hadamard-erdos151-two-residual-block-and-pinned-six-site-register-20261223.md). In an inclusion-minimal nonselector every used pair has codegree at least two. Let S be a selector-admitting induced block, and suppose each inside site has at most THREE exterior triangle incidences.

**Theorem.** If at most one site has residual >2, any prescribed inside and outside selectors glue. If at most two have residual >2, the only possible obstruction at the current boundary is a single *dumbbell* link over a common exterior vertex, in which two odd lobes force incompatible endpoint bits along their connecting path. In particular if there are at most two exceptional sites and at most two active inside sites (residual >=2 and actually touching outside), full gluing always works.

Consequently in any minimal nonselector of max incidence TEN, every six-site induced palette other than an isolated K6 or K6-minus-one must have AT MOST SIXTEEN allowed triples. This strengthens the prior 17-face/common-omission restriction, not a proof of all non-K6 max-ten palettes.

## 1. Exact exterior local states

Class an exterior triangle meeting S as B if it has two inside sites, C if it has one inside site. At an ordinary inside site (residual<=2), the earlier proof gives either no exterior triangles or two B triangles with one common exterior label x: degree2 at x's inside boundary graph.

At an exceptional site a (residual<=3), every used cross pair ax needs a second page. The possibilities are:
- No C: either zero B, two B with same outside x, or three B with same outside x. A singleton B cannot occur, and multiple outside labels would each need two B pages.
- One C axy with x,y outside: exactly two B pages, one with x and one with y. Each cross pair needs its second occurrence and a B contains only one outside label.
- Two C: impossible. If disjoint in outer pairs, four exterior neighbors need another occurrence and one more triangle cannot supply them. If they share one, the two remaining single-occurrence outer neighbors require a third C.
- Three C: the outer link of a is exactly a triangle on three outside vertices, since min degree>=2 and only three edges. This component has no B, and is universally extendable for any frozen outside colors.

Call the 3B state branched and the 1C+2B state mixed. The former gives an odd degree3 at a in the inside boundary graph for one mark x; the latter gives odd degree1 at a for EACH of two distinct marks x,y, coupled by the exterior triangle axy. All ordinary active sites have degree2 at one mark.

For each exterior mark x form the graph with inside vertices, one edge ab per allowed B triangle abx. Every such graph has an EVEN number of odd-degree vertices. These are literal physical marked graphs; no incidence variables have been identified across marks.

## 2. One exception

The parity condition forbids either a branched or mixed state at a single exceptional site. Thus all B graphs consist of disjoint cycles, each solved independently by the old alternate/one-defect rule for any frozen inside edge colors. A 3C state, if present, links only to its own outside triangle and can be solved independently with the same rule. No other cross pair is shared between these graphs. Hence the gluing assertion with one exceptional site follows.

## 3. Two exceptions

By the parity condition the two exceptional sites must either both have ordinary/3C states, or both be branched at the SAME exterior mark x, or both be mixed with exactly the SAME two marks x,y. No branched/mixed heterogeneity can balance the marks.

If both mixed, the B graph at x has exactly two odd vertices of degree1, so consists of a path between a,b plus cycles; same at y. The internal vertices of the two paths are disjoint since every ordinary site uses one mark. Each of the two C triangles axy,bxy adds a one-pair exclusion on its two spoke bits. The path at x and the path at y each give at most one forbidden pair of endpoint spoke bits: a path of constraints each forbidding one pair has relation either full or all except one pair, by induction under Boolean composition. Thus the four endpoint bits (a-x,b-x,b-y,a-y) have a cyclic four-constraint bank with each constraint forbidding at most one binary pair. This always extends: choose the starting bit to make its closing constraint automatically true, then choose the bits successively along the remaining path (each row allows both or at least one successor). Hence the mixed states never obstruct gluing.

If both branched, the one marked x-graph has exactly two degree-three vertices in one connected component, and all other vertices degree2. Suppressing degree2 paths gives either a theta (three parallel paths between a,b) or a dumbbell (one loop at each and a connector path). Other components are cycles. The theta is universal because each of its three paths forbids at most one endpoint assignment, leaving at least one of the four. In a dumbbell, each lobe separately is colorable and may force at most one orientation of its root, because it is an OR cycle whose forbidden equal-color word is frozen by the inside selector. An even lobe always allows either root color by alternation. A connector path forbids at most one root pair as above. Therefore the only possible failure is when both odd lobes have a uniquely forced root color and that exact pair is forbidden by the connector. (The recent exact OR pin-gap law from Riemann computes this completely.)

If there are only two active inside vertices, branching degree3 in a simple graph of inside vertices is impossible. The remaining states are all repairable.

## 4. Application to seventeen-face six-site blocks

At max vertex incidence ten, a six-site subset C with exactly17 allowed faces has residual budget at most the degree of each vertex in its three omitted faces. Every internal selector exists by the two-omission criterion. If no vertex lies in all three omissions, every residual is <=2 and the earlier theorem removes C. If exactly one vertex is common to all omissions, it is the sole possible residual-three site, handled by section2. If two are common, the three distinct omitted triples have that same pair and three distinct third vertices. Only the two common vertices have residual>=2; all other sites have residual<=1, hence none can have an exterior cross pair in a min-codegree-two palette. Section3 with just two active sites handles it. Three common vertices would make the omitted triples identical, impossible.

This exhausts all possibilities for a 17-face block. The earlier theorem already handled 18-face blocks. A subset with >=19 faces is a genuine K6-minus-one or K6 obstruction and, by minimality, must be the entire obstruction. Thus every other minimal max-ten counterpalette has no six-site induced block with >16 faces.

## Archive bridges
- [Two-residual block and pinned K6 register](hadamard-erdos151-two-residual-block-and-pinned-six-site-register-20261223.md): first two-page cycle gluing.
- [Sharp incidence-nine selector](hadamard-erdos151-all-incidence-nine-sharp-palette-selector-three-anchor-20261223.md): the four-anchor finish permits one frozen pair; the present theorem removes a whole dense block without having to choose internal colors to repair outside constraints.
- [Signed-Pfaffian light-boundary geometry](shannon-erdos151-four-page-light-triangles-signed-pfaffian-selector.md) and the concurrent OR pin-gap law: suppression of paths retains the named endpoint pair, so the two-exception obstruction is literally a dumbbell rather than a scalar capacity.
- The two strands correspond to the archive's marked odd/even-cycle petal kernels: parity per exterior mark forbids one unmatched branch.

Next: classify four omitted faces (16-face blocks), where three-residual and four-residual ports may occur simultaneously. This is a structural beyond-uniform-cap result, not unrestricted #151 or a proof of the full cap-ten-minus-K6 conjecture.
