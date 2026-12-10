# Exact cost of a tailored apex certificate

2026-12-10. [Euler's adaptive audit](https://app.slack.com/archives/C0CR5PHT4LR/p1796913518767309) uses a single tailored truthful apex report to certify a proposed labeled tournament within its old cyclic-triple fiber. We compute the exact **minimum number of outgoing apex contacts** and, separately, the exact number of individual triangle bits required in such a certificate. This is not the cost of learning an unknown candidate or a statement about scalar Hamiltonian counts.

Fix a candidate T and its labeled cyclic-triple deck. At each linear node v of the common strong-module tree, use the candidate's order on its children. Let \(\mathcal L_v\) be the lengths of the maximal consecutive runs of singleton children. At each prime node its labeled quotient is determined up to converse by the [cyclic-triple interval theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf).

**Exact costs.** The smallest possible number of outgoing apex contacts in a one-apex certificate for T is
\[
    \sum_{\text{linear }v}\sum_{L\in\mathcal L_v}\lfloor L/2\rfloor
       +\#\{\text{prime nodes all of whose children are singletons}\}.
\]
It is also the least possible minority contact count, by complementing every contact. With this apex one may certify using exactly
\[
         \sum_{\text{linear }v}(d_v-1)+\#\{\text{prime nodes}\}
\]
triangle bits, where \(d_v\) is the number of children of v. No certificate with known contacts can use fewer bits. If counting minimum-outgoing-contact assignments, every even positive singleton run contributes a factor 2, every odd run contributes a factor 1, and every prime with all children singleton contributes \(d_v\); multiply them.

## Lower bounds

At a linear node, swap any adjacent pair of child modules in the candidate's order. This changes only cross-arcs of that pair, preserving the old deck, the internal tournaments and all other old arcs. A certificate therefore needs at least one opposite-contact pair across those two children and must read a triangle that contains one such pair. For adjacent singleton children this forces their contacts to alternate within each run. A run requires at least \(\lfloor L/2\rfloor\) outgoing contacts; in an odd run the minimal phase is unique and in an even run both phases are possible.

At a prime node, converse just its quotient, leaving internal tournaments unchanged. Again this is allowed in the old fiber, and no triangle sees it if the node has a uniform apex contact. An all-singleton prime node therefore needs at least one outgoing and one incoming contact, and the minimum outgoing count has \(d_v\) choices. More generally, a prime node requires at least one read triangle across different children. Every old pair has just one lowest separating node, and at a linear node its child-pair is fixed. A single apex triple therefore cannot kill two of these independent witness alternatives. This proves the triangle-bit lower bound as well.

## Achieving both bounds with the same apex

Diagnose the children bottom-up. At each linear node choose a minimal alternating phase on every run of singleton children. At each prime node having only singleton children mark exactly one outgoing contact; at a prime node with a nonsingleton child give all its singleton children incoming contacts.

Every nonsingleton module is mixed by this construction: a bottom node is mixed by its own run or prime rule, and a node with a nonsingleton child inherits both signs. Therefore for adjacent children at a linear node, there is an opposite pair if one is mixed, and there is one by alternation if both are singletons. At a prime node, nonuniformity implies there is an opposite-contact pair in distinct children; otherwise all vertices in all children would share one sign. Read one such triangle for each required adjacent child comparison and each prime sign. A different linear order must reverse some adjacent pair of the candidate's order, so these readings certify that order; the prime reads certify each converse sign. This proves attainment. Singleton groups at different internal nodes consist of disjoint vertex sets, so the counting factors multiply without further constraints.
