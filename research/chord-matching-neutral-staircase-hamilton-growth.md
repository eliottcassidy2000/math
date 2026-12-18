# Adding a neutral staircase column: exact Hamilton growth for a chord matching

The [outer-chord signed Collatz model](https://github.com/eliottcassidy2000/math/blob/13ad74af565b78450e930f2d46322a8ac8caf6ad/research/gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md) has m reversed arcs forming a matching, all with low targets below all high sources. Keep each endpoint fixed as a marked position in the order, and add t neutral vertices between the two shores (all their incident arcs follow the increasing order). This operation preserves every old comparison. It is an exact abstract enlargement, not a claim that all new boards lie on geometrically scaled circles.

For t≥1 the Hamilton-path count is an integer linear combination of 1^t,2^t,…,(m+1)^t. Its largest base is always present, with positive leading coefficient. In the minimal board with only the 2m endpoints outside the neutral band, that leading coefficient is m!. More generally it equals m! times the product over old vertices outside the band that are not marked of

    1 + (number of low endpoints below v),    on the low side;
    1 + (number of high endpoints above v),   on the high side.

Proof: expand the marked-arc products into signed ordered blocks as in the compiler. Suppose k blocks were used and f of them are forward (sign minus). No two forward blocks can be consecutive: their connector would go from the high shore back to the low shore. Each neutral vertex can be assigned to any of the k+1 gaps except the two neighboring gaps of each forward block. Those excluded pairs are disjoint, so its number of choices is k+1−2f. Within a chosen gap the order is forced. A zero-base term vanishes for t≥1. For the largest base m+1 we must choose all m arcs backward. Every permutation of these blocks then works, and an outside vertex has exactly the displayed number of gaps in any permutation. This proves the formula.

In particular, if k is odd, all corresponding signs at depth t contribute a multiple of 2^t. This is a statement about the subset coefficients of the marked expansion, not the parity of individual arc reports. The exponential bases arise by retaining the allowed gap count rather than treating neutral vertices as adding an independent sign.

## Two marked arcs: two different classes at identical reversal count

Write the four endpoints a<c<b<d. For the minimal board with t neutral vertices, put
* crossing reversals b→a and d→c: H(t)=2·3^t+4·2^t−1;
* nested reversals d→a and b→c: H(t)=2·3^t+5·2^t−1.

In both cases the empty term gives +1, both-backward gives 2·3^t, and the mixed two-block terms give −2: exactly one order in each of the tests “smaller low endpoint first” or “smaller high endpoint first.” The one-backward terms are 2^(gap−1) signed with no correction from the forward term when t≥1. They sum to 4·2^t in the crossing case and 5·2^t in the nested case. Thus the first counts (t=1) are 13 and 15, and the gap is exactly 2^t at every later stage. The two boards agree on how many arcs were reversed and on the leading 3^t term, but named pairing data decides the lower layer. These are new exact attained subfamilies, not an all-odd selector for Chan–Pak or a bound on the Gauss discrepancy.
