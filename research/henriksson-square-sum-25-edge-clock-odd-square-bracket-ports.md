# The Henriksson switch on actual square-sum edges

The exponent coincidence 9+16=25 becomes a literal orthogonal transport on the earlier [square-sum node-to-edge forest](https://github.com/eliottcassidy2000/math/commit/fa3552cfb280e1279fd054cb18419c5f0efccad3), and the [September {2,3,11} bracket rule](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f) identifies three physical ports of which exactly two are traversed. The [Henriksson polynomial](https://hexagonmath.org/pdf/2612.03876v1) is realized here as an exact finite determinant, not derived from the arithmetic prime-packet proof.

## 1. From twelve sites to the clock

In Q_n, join distinct positive integer sites when their sum is square. At n=12 the three path components have 3,4,5 sites. The last three one-neighbor births at 16,17,18 attach the edges 9--16, 8--17, 7--18, all of square level 25. As in the repository convention, keeping just these late leaf births and the old edges gives 4,3,5 edges in lineage order. This is a move from sites to edges, not a claim about all edges of Q_18.

Keep the full graph Q_25 for the next operation. Site 18 has the sole neighbor 7. Deleting it leaves this unique Hamilton cycle up to reversal and starting point:

    2,7,9,16,20,5,4,21,15,10,6,19,17,8,1,3,22,14,11,25,24,12,13,23,2.

For uniqueness put status unknown on the square edges after deleting 18, then at each vertex require total included degree two. If two are already included, exclude the remaining; if exactly two are still available including those already included, include both. This deterministic propagation settles all edges: it leaves exactly the displayed cycle. For a transparent integer replay:

    E = {(i,j): 1<=i<j<=25, i,j != 18, i+j in {4,9,16,25,36,49}}
    F = set()
    repeat:
        for each i != 18:
            e = edges of E incident to i
            if len(e)==2: F |= e
            if len(e & F)==2: E -= (e - F)
    until neither set changes
    assert len(E)==len(F)==24

All three late leaf edges survive in the new carrier: the first two are cycle edges, and the third is the sole extra edge used in the next step.

## 2. An orthogonal Euler factor supported on the edge-incidence graph

Use as 25 state coordinates the 24 directed cycle-edge positions (one orientation) and the extra edge 7--18. Put the port at 7. The incoming cycle edge 2--7 is at square level 9, the outgoing 7--9 is at level 16, and the extra edge 7--18 is at level 25. This is exactly the 3–4–5 triple of square roots, read at *one* physical vertex.

Advance along the oriented cycle everywhere else. At 7 map the incoming cycle coordinate and the extra coordinate to the outgoing cycle coordinate and the same extra coordinate by the real orthogonal block

    [ -t            sqrt(1-t²) ]
    [ sqrt(1-t²)    t          ].

All nonzero transitions are between incident edges, or the hold on the extra edge itself. In particular no non-square arc between original sites is inserted: the edge change stores the common site 7 once rather than demanding a closed 25-site tour through a degree-one vertex. At t=0 the two routes exchange and the transport is one 25-cycle in the edge register. At t=3/5 the magnitude of the second switch coefficient is 4/5, so the same local 3–4–5 triangle can write a rational orthogonal switch on its square levels. That value of t is a choice, not required by the formula.

The polynomial of the operator is exactly

    det(I-z U_t) = (1-tz) + t z^24 - z^25.

To see this, the only nontrivial elementary circuits in the directed transition support have lengths 1, 24, 25. Their weights are t, -t and 1-t², respectively; the first two circuits are disjoint and contribute their product at length 25. The coefficient at z^25 is therefore -t²-(1-t²)=-1. This is the actual polynomial used for Henriksson's degree-25 prime switch. The earlier forest transition selects three late 25-contacts; the square-sum cycle then determines the 24-step bypass by incidence rather than treating 24 as an external label.

## 3. What the three bracket primes do on this same circuit

For a prime p in the odd-square bracket below the next odd square S, doubling stays inside exactly when the odd-square contact S-p lies strictly to the right of p. The archive classification gives the three cases and here are their nearest *future* odd-square contacts:

    p    next odd square    unique first contact    on the cycle?
    2           9                   2--7                 yes (the switch)
    3           9                   3--6                 no
    11         25                  11--14                yes

The missing port at 3 is forced: site 6 already uses 6--10 and 6--19 because 10 and 19 both have degree two (in Q_25 minus 18). In fact 6 is another square-level 9/16/25 junction, and here the first level is the excluded one. The bracket detects that a contact is available, whereas the edge clock tells whether it is traversed. The 11-contact survives but is not the chosen switch. Thus the bracket exception at 2 locates the incoming clock port, and {2,3,11} supplies exact controls that distinguish availability, selection, and routing. This uses the user's bracket tradition rather than an order-mod-11 substitute.

One can put the same switch using the omitted 3--6 edge as the extra state, and attach it at 6 on the same cycle instead of attaching 7--18 at 7. The polynomial remains identical, but the marked bracket register changes from a 2-port to a 3-port. If both extra states are retained at their respective sites with parameters t,u, eliminating the two scalar holds gives
    det(I-z U)=(1-tz)(1-uz)-z^24(z-t)(z-u).
Thus even the two-tap determinant cannot infer which of these two labeled sites carries which parameter. The marked square-sum graph can. That is a concrete transfer to the Euler-factor versus integral-comparison project, and not a GRH conclusion.
