# Cheapest prime-compatible pair-chart bank

The [worst multiplier for all local charts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fb0fc2152516817f7c72e1bad845eb5a6a5ebb70/notes/k-local-interpolation-sharp-gluing-loss.md) asks what remains after all pairs have passed. Here the different question is how many physical pair charts suffice to infer all those pair tests. This does not claim that all pairs imply global interpolation.

Take distinct integer addresses x_i and a finite set of primes. Pair (i,j) passes at p when y_i=y_j mod p^v_p(x_i−x_j). For any depth h>=1, the read-edge subgraph induced on each cluster x mod p^h must be connected, and this is sufficient. For sufficiency, pass equality along a path. Conversely, if one cluster is disconnected, put p^(h−1) on one component and zero outside it. Every checked edge inside that component or its complement has zero difference; every checked edge leaving the cluster has valuation less than h. The missed pair test across components fails. If needed, multiply the witness by powers of all other designated primes large enough that their complete pair banks pass.

## A common physical bank across two primes

For a single prime, form the residue cluster tree, omit its depth-zero requirement, and contract the repeated unary levels. In each nontrivial positive-depth cluster put one graph vertex for each child. Send each physical pair to the unique quotient graph whose endpoints are in different children (their least common cluster); send unit-distance pairs to loops that never help. Keep parallel edges with distinct physical marks. Bottom-up, satisfying all connectivity tests is equivalent to spanning each quotient graph. Thus they define a direct sum of graphic matroids on the physical pair set. A basis has n−c_p edges, where c_p is the number of distinct residues modulo p. This proves the single-prime sparse certificate for pairs even with arbitrarily deep internal clusters.

For two primes p,q, let mu be the size of a largest set independent in both such matroids. Then the exact minimum number of physical pair charts is

    (n−c_p)+(n−c_q)−mu.

Indeed any valid bank contains a basis for each hierarchy, and their intersection has size at most mu. Conversely extend a maximum common independent set to a basis on each side; the intersection cannot be any larger, and their union attains the formula. This is an ordinary matroid intersection problem on named pairs, not a separate tree optimization in each prime. The need to keep the physical edge set is the same issue as the [marked gluing test](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md).

At addresses (0,4,3,1), CRT gives two residue pairs mod 2 and two *different* pairs mod 3. All four specified edges are mandatory, even though each individual hierarchy needs only two and all four vertices already fit in an ordinary three-edge spanning tree. All positive valuations in this example occur at 2 or 3, so four is also the exact integral bank.

With no fixed bound on the number of primes, the minimum can equal the full complete graph. Assign a different prime >n to each unordered pair. At the prime for {i,j}, prescribe their addresses to have the same residue and all other addresses to be distinct and separate from that residue. Realize the simultaneous assignments by CRT, choosing distinct integer lifts. For each designated prime its single two-vertex cluster forces the corresponding edge. No other prime can remove that necessity. Thus the separate existence of sparse local banks is not a proof that a sparse marked *integral* bank exists.
