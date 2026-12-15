# Three primary supports already make weighted clock-check selection NP-complete

The [threshold connectivity criterion](https://github.com/eliottcassidy2000/math/blob/7e5914e30fff32254ebfc922fe936882c69b83fb/research/witt-clock-exact-overlap-graph-threshold-connectivity_20261215.md) says a universal comparison bank must connect the induced support of each required prime-power order. [Two primes admit the matroid-intersection algorithm](https://github.com/eliottcassidy2000/absolute-shtuka/commit/0c3aca1e323bdd8532509d940e5cccb25f9413a4). With an allowed-pair graph and comparison prices, three coefficient primes are already enough for NP-completeness. All orders are squarefree and can be chosen from 2, 3, 5 and 30. With unweighted comparisons the same reduction gives NP-completeness if the number of coefficient primes may grow.

## Construction

Use [perfect three-dimensional matching](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf), with three parts of size q and a set of triples. If a part vertex has no triple, the matching instance is trivially negative; otherwise proceed.

* Make one root chart o, and one chart x_t per triple t. Give all of them order 30.
* For each part vertex give its hub chart the corresponding single prime order (2, 3 or 5).
* In the allowed-pair graph include the three links from x_t to its three hubs, and the one selectable edge o x_t. Include no other edges.

Include all links for free. In each primary support this leaves the root isolated and one connected hub component for every element of that part. A selectable edge o x_t joins the root to its hub component in all three primary supports at once. Thus a universal bank uses at most q selectable edges iff the triples used are a perfect three-dimensional matching: the q edges must cover all q hubs in every part. This remains a reduction with positive prices: if M is the number of links, price each link at 1 and each selectable edge at M+1, and set the budget to q(M+1)+M. An extra selectable edge exceeds the budget even with every link removed. Any solution with some omitted links may add them in the free-link argument without changing the set of chosen triples. Prices are polynomially bounded, and connectivity is checked in polynomial time.

For unweighted comparisons mark every link e with its own extra prime q_e, placing that prime in exactly the two endpoint orders. The q_e support forces e. Set the budget at M+q; the remaining choices are the same selectable edges. Distinct primes of polynomial size suffice, so the factorized construction and its squarefree order labels have polynomial bit size. This unweighted reduction uses more than three coefficient primes. Neither reduction claims hardness for a complete allowed-pair graph, or for exactly three primes with unit prices.

The complexity belongs to choosing which comparisons to run; checking a specified bank is still just graph connectivity. It is not a statement about the complexity of the pinned Lean caller or about polynomial hierarchy noncollapse.
