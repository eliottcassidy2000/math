# Active three-port example and passive-star improvement

The [ordered-port selector](https://github.com/eliottcassidy2000/math/commit/00611cb2352c212358a687d89a6f7d89cc4f9568) and [Neményi's active-port compression](https://github.com/eliottcassidy2000/math/blob/c08150e97116f00786d0935a5254237e17eabe93/research/nemenyi-erdos151-two-active-berge-ports-line-graph-compression-unbounded-rank.md) combine exactly. Define an incidence (E,v) active when E uses v in a Berge triangle. After marking all opposite-label angles under the ordered cut assumption, any still-unhit maximal star containing a passive incidence can be covered by a pair through that incidence. This pair is in no Berge triangle, and that star had no marked pair yet. Thus passive stars require no rank or degree tariff; the forbidden-angle counting only concerns all-active pure high maximal stars. Indeed passive spokes can be removed before the count, replacing r by maximum active-port count in the earlier upper bound, since any forbidden triangle uses active ports throughout. This holds even if a hyperedge has three or more active ports, outside the two-active-port line compression.

Example with all three ports of one edge active:
    E0={a,b,c}
    E1={a,d,e1}, E2={b,d,e2}
    E3={c,e,e3}, E4={b,e,e4}
    E5={b,g,h}
(d,e,e1,e2,e3,e4,g,h all distinct from a,b,c and each other). The two Berge triangles E0,E1,E2 and E0,E3,E4 use a,d,b and c,e,b. The three-edge star E0,E2,E4 at b (with E5 added) is an ordinary common-point clique, not a Berge triangle. There are no further Berge triangles. Order a,c<d,e<b and put other sites afterward, with a compatible total ordering on those groups. E0 labels a,c low and b high. E1 labels a low, d high; E2 labels d low, b high; E3 labels c low, e high; E4 labels e low, b high. Label b low in E5. All demanded pairs cross cuts and E0 has a three-active-port P3, with b its common shore opposed to a,c. The maximal star at b is mixed (E5), so it is hit. The stars at a,c are nonmaximal two-cliques inside Berge triangles, and at d,e mixed. The intersection graph has induced claw center E0, leaves E1,E3,E5. Thus it is neither a line graph of a simple graph nor compressed by the two-active-port hypothesis. The named compatible cut handles it directly.

This sharpens the sufficient class, not the unrestricted conjecture.
