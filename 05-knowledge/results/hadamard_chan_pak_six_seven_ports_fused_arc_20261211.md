# Six and seven genuinely independent tournament ports with one fixed +2 arc

This extends the [four-port board](https://github.com/eliottcassidy2000/math/commit/9b097a23de30eac6cae24d72b97561009b546ba9) and [Euler's five-port extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797008964470549). The fixed physical arc is always 1→0, reversed to get the high side. The five untouched singleton labels remain 0,1,3,4,8.

Use Shannon's nine-vertex lower board, reproduced in the replay. Prepend three successive ports to the chain 7→5→2→6:
```
new label   beats among untouched singletons
9           {3}
10          {0,1,3}
11          {3}
```
Each new label beats all already present ports and loses to the remaining untouched singletons. Stop after label 10 for six ports or label 11 for seven. Adjacent ports have different singleton contacts; nonadjacent ports are distinguished by an intervening port. Every new port is reachable from 4 and reaches 3, so the seeds and all positive transitive expansions remain strong.

```
ports   seed count pair   full route sectors   arc-using route sectors
6       8909, 8911        1440 each             486 each
7       39295, 39297      7680 each             1458 each
```
In both cases the signed difference is +2 at the all-one run vector and zero at every other sector. As usual each sector with r_i visits to port i contributes the product of the ordered surjection counts onto r_i nonempty runs. The signed count is thus exactly two for every independent choice of positive transitive block sizes. For cross-checks, doubling the front port alone gives 24855→24857 and 159923→159925; doubling both front ports gives 86293→86295 and 613545→613547. These checks use vertex-subset Hamiltonian-path DP independently of gap enumeration.

## Fuse the edited arc before counting

Any compressed path not traversing the edited arc survives unchanged. For the others, collapse 1,0 (low) or 0,1 (high) to a single *oriented* marker E. An incoming edge at E reads the first endpoint; an outgoing edge reads the second. This leaves only four fixed landmarks E,3,4,8. For each of their 24 orders, on each of the five gaps place any ascending subsequence of the port chain. A gap contributes one to every included coordinate's run count. The only adjacency tests on its nonempty subsequence are at its two boundary ports. Empty gaps directly test their neighboring landmarks. Multiply the five sparse gap polynomials and discard vectors with a zero coordinate. The replay gives both this signed-only certificate and the independent full tensor.

All chain ports see 0 and 1 identically, including the new ones. So in the fused view both boards use the same nonempty gap tests; the difference is in the permission to leave a gap between adjacent landmarks empty. This turns the question of unbounded genuine ports into a finite linear representation: for each fixed landmark order, each gap has states empty, last port can exit, and last port cannot exit. Read ports from left to right. A new port may be placed in any nonempty subset of gaps, first checking its entrance where a gap is empty and then overwriting that gap's exit bit. The degree recorded is the number of chosen gaps. The final signed read checks the nonempty exits and subtracts the two empty-gap permission products. Thus a word of port-contact types acts via at most 24·3⁵ states, independently of the size of the port alphabet or widths. A finite-span invariance certificate on this representation could certify an unbounded family; the explicit six and seven port boards do not rely on such a certificate.
