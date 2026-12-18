# Exactly which six pair faults have both invisible marginals?

On an odd Mersenne clock N=2^m−1 (m≥3), suppose distinct reports each change by ±1. Impose the endpoint XOR check, zero signed sum within every step layer, and zero signed sum at every named positive-edge start. Then there are no nonzero patterns of fewer than six reports. At six the patterns are **exactly** the three-layer commuting hexagons, with

    2N * binomial(m,3) signed patterns

(counting global sign reversal separately). Thus there are 620 at 31 sites. The conditions here are stronger than just passing one scalar layer check and one positional moment.

## Classification and the factor of two

Represent a report of step A starting at x by the edge (A,x) of the bipartite graph of layer labels and physical starts. Both balancing conditions say that every vertex has the same number of positive and negative incident fault edges. Decompose into alternating cycles. A nonzero pattern of at most six reports is therefore a single alternating four- or six-cycle.

At a four-cycle the two layers A,B and two starts x,y occur once in each sign. The starts already cancel in endpoint XOR, so the four ends x+A,y+A,x+B,y+B must pair. Equalities across edges of the same layer or same start are excluded; cross-pairing needs x+A=y+B and y+A=x+B, which gives 2(A−B)=0 modulo odd N. Impossible.

At six write the positive slots as (A,x),(B,y),(C,z), and the negative slots as (A,y),(B,z),(C,x), after choosing the direction of the 3-cycle pairing. The endpoint check forces equality of the *multisets* of positive and negative ends, not just their XOR: cancel the common multiset. Each side then contains at most three ends, every uncancelled multiplicity is even by XOR, and the sides have equal size. If both sides contain two ends, they are double points u,u and v,v. The sum of positive ends equals the sum of negative ends mod N by the two balances, so 2u=2v and hence u=v, contradicting cancellation.

For a positive end there is exactly one possible negative match: neither its layer nor its start can agree. Thus the equations are x+A=z+B, y+B=x+C and z+C=y+A. They give

    y=x+C−B,       z=x+A−B.

The three starts are distinct because the steps are distinct. Conversely these sets pass all checks and trace the six-edge walk with increments +A,−B,+C,−A,+B,−C. The other pairing direction is distinct; order the three labels canonically before choosing the direction and x, the start of the positive report in the first layer. Hence precisely 2N possibilities per unordered step triple. The [original hexagon construction](./mersenne-six-fault-hexagon-all-positional-moments-blind.md) also allowed independent sign reversal after parametrizing both directions. Those parametrizations already contain both signs: reversing the traversal and reanchoring at the other step-A edge produces the same signed fault pattern as reversing every fault sign. Its mixed square-length checksum remains valid.

## Exact small check

For N=31 and layers 1,2,4, generating both traversals at every start and both global signs yields 124 records but only 62 signed edge sets after sorting by (layer,start,sign). There are ten layer triples, proving the reported 620 total. This does not restrict six-report faults with nonvanishing positional or layer marginals.
