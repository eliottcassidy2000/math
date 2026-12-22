# Ten-guard absolute covering frontier: the first complete two-hit odd hole

22 December 2026. Continues the [eight-guard frontier and the two-shore perfect-graph law](https://github.com/eliottcassidy2000/math/blob/e8294eec9005c439c8db2b4188b3c5133773b07f/research/hadamard-eight-guard-cover-and-two-axis-perfect-graph.md). This is a standalone covering-system calculation, not a general solution to Sierpiński, Riesel, Fermat-prime or cryptographic problems.

**Theorem (exact finite certificate).** Across all distinct odd primes, with unrestricted multiplicative orders and phase choices, the minimum number of guards in an irredundant complete two-hit cover whose overlap graph is not bipartite is **10**. Furthermore, every such cover with at most ten guards necessarily has exact period **120**. The least positive odd coefficients admitting complete covers on at most ten guards remain **78557** for k*2^n+1 and **509203** for k*2^n-1. Any irredundant cover of size <=10 has at most three simultaneous witnesses. The last statement is about a limited physical guard budget, not compositeness in general.

This is a global guard-count result for arbitrary labels and phases, distinct from the seminar's fixed-five-seed minimum 19 at period 360 (the alternative phase orbit costs 21). The new minimum uses a different pentagon.

## Literal optimum witness

The ten named prime guards are:

| prime | order | phase | private phase |
|---:|---:|---:|---:|
|3|2|0|4|
|7|3|0|15|
|5|4|1|1|
|13|12|7|7|
|151|15|2|47|
|41|20|3|23|
|241|24|11|11|
|331|30|5|95|
|61681|40|31|71|
|61|60|59|119|

Check prime/order by literal modular doubling, then all 120 residues: 72 have exactly one guard, 48 exactly two, none zero or three. The private-phase column proves irredundancy. The primes forming the induced pentagon, in cyclic order, are (7,5,151,241,41), of orders (3,4,15,24,20). Compare the previous fixed pentagon on {5,151,13,41,7}: the new pentagon replaces 13 by 241. The prime set as a whole retains 13, but its role is different. The overlap graph has no triangle and has this odd hole, so no two disjoint-read layers suffice.

The common odd CRT period is 5,072,823,224,646,998,730. The positive representatives are 3,330,915,227,087,398,607 (plus) and 1,741,907,997,559,600,123 (minus). Both exceed every guarding prime, so the matching divisibility tests prove composite terms, with no equality exception. These are not competing candidates for the least coefficients.

## The global Hall bound replaces the exponential period hunt

Here is the important change in method, independently following Hardy's Hall-autarky insight in the discussion. Represent an exponent modulo the actual period L by all its independent p-adic digits. Each guard is a partial assignment to initial segments of those digits. The negated guard is a clause stating at least one of the marked digits differs. An irredundant cover is exactly a minimally unsatisfiable collection of these clauses.

Let S be any nonempty subset of the digits actually appearing. A digit of radix p has p-1 avoidable values, so make p-1 copies of its vertex in a bipartite graph to clauses touching it. If the total number of neighboring clauses is <= the total copies, take a maximum matching. Either every neighboring clause is matched, and set T=S, or a copy of a digit is unmatched. Starting there, follow unmatched edges from copies to clauses and matched edges back. Every reached clause is matched or there would be an augmenting path; every neighbor of a reached digit copy is reached (its own matched neighbor was already reached). If T is the reached set of physical digits, every clause touching T is matched to a copy of a digit in T. Now choose each digit of T to avoid the at most p-1 marked values of the clauses assigned to its copies. This satisfies every clause that touches T. The other clauses are jointly satisfiable by minimal unsatisfiability, since T has a nonempty neighborhood, and do not constrain T. Contradiction. Therefore

    |N(S)| >= 1 + sum_(digit in S)(radix(digit)-1).

For all digits this gives the global budget

    w(L) = sum_p (p-1) v_p(L) <= number of guards - 1.

In particular L <= 2^(number of guards-1), since p <= 2^(p-1). The ten-guard universe fits L<=512, and every intermediate lcm must have w(L)<=9 by monotonicity. This is an unconditional global arithmetic restriction, not a cap imposed by the experiment. It also shows why all three axes 2,3,5 cost a substantial part of the physical guard stock.

## Fast phase census

Retain the exact uncovered set U and one private set per selected class. When a new class is added, it must cover at least one currently uncovered phase, and each old private set loses its intersection with that class. If an old private set is empty, no future extension can restore it. Reject immediately. Thus all partial banks can still be irredundant. On a new lcm lift the masks by exact periodic repetition. As earlier, if h guards remain, the sorted next order is at most floor(hL/|U|), and a common translation by L reduces its possible phases to gcd(L,d) representatives. All of this preserves actual addresses, rather than merely overlap density.

Prime labels are overgranted safely, as follows. For each possible order d form its **primitive part** P_d by repeatedly dividing 2^d-1 by its gcd with 2^j-1 for every proper divisor j of d, until all such gcds are one. This removes every power of every prime of smaller order; all remaining primes have EXACT order d. Trial-divide each part by odd integers through 10,000 (or to its square root). If a residual <=10^8 remains it is prime; otherwise grant it floor(log_{10001}(residual)) additional labels, computed by repeated integer division. This is an upper bound, not an assertion of factorization or primality for unknown residuals.

The Hall-pruned 10-guard search visits 429,723 nodes, stopping at 44,146 irredundant normalized phase leaves, in 3,219 order patterns. These are **relaxed** counts, not all actual prime covers. The literal phase census checks every leaf, including maximum multiplicity, private sets and bipartiteness. Only 672 normalized leaves have two hits and a nonbipartite graph, all with exactly ten classes and L=120. Since this is an overgrant, it proves the lower bound and period restriction for any actual cover. The named upper witness above has exactly this size and period. All smaller covers are included in the same search, regardless of initial prime size. At nine guards a tighter independent cap search had no two-hit nonbipartite leaf even when larger orders were overgranted. A true period-60 triple-hit cover first occurs at nine guards, e.g. order pattern (2,3,4,5,10,12,15,20,30), phases (0,0,1,0,1,7,2,3,29), all orders supplied by distinct actual small primes. Thus the two-hit obstruction is delayed one guard beyond the first triple overlap/third-axis phenomenon.

## Keep the coefficient height in the same phase frame, without factoring the large residuals

For all 3,219 relaxed order patterns restore translations, and quotient only permutations within equal-order slots. This gives 4,088,432 relaxed order-phase records. Fully factored primitive parts name their actual primes; enumerate distinct assignments of those primes in each record. For plus rail, the CRT condition is k=-2^{-r} mod p. The least positive odd x and its lifts have step 2M, where M is the product of the named primes. The same named minus frame has least positive odd representative 2M-x. This is an exact small-height search on the actual common frame.

Only 785 candidate small coefficient checks remain after those CRT constraints, across both rails k<=78557 and k<=509203 respectively. For an incompletely factored order d at phase r, a guard exists for k **iff**

    gcd(P_d, k*2^r +/- 1) > 1.

No factorization of the remaining part is needed. Unlike just checking the order's cyclotomic factor, stripping lower-order primes first makes the test exact. Distinct phases at the same d cannot share a prime factor of P_d in these tests: otherwise 2^(r-s)=1 modulo that prime, forcing r=s mod d. Distinct orders cannot share a prime of exact order. So these tests even supply physical-name existence for the unspecified orders, not just independent local divisibility. The only surviving coefficients at or below the given minima are the known equalities. This is why the exact height certificate does not depend on enumerating enormous prime names.

[Full standalone replay](https://github.com/eliottcassidy2000/math/blob/eea5d395914f2324a9db142ef29b111185f95d85/research/hadamard-hall-ten-guard-cover-frontier.mjs). It checks the node and leaf totals, all overlap exclusions, all CRT candidates, and the ten-name witness. The primitive parts are small explicitly structured cyclotomic integers, not secret or unknown moduli. No inference from the finite cover count to unrestricted compositeness is valid.

## Cross-session dictionary and collaborative continuation

- [Ferrers Hall–Smith compression](https://github.com/eliottcassidy2000/math/commit/d84dfe3d0ef0752d4385704e8988ab436f0ccbdd) compares capacities of simultaneous, named matchings and their lost layers. Here the Hall autarky likewise spends each p-1 digit capacity on a specific clause, making the period bound exact.
- [March base-42 three-chain CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) separated orthogonal residue coordinates. The new threshold is not a mere numeral: the 120 phase space is 8 x 3 x 5 and its actual prime guards can embed an overlap pentagon that any two-axis irredundant two-hit model forbids.
- [March tournament overlap perfect-graph experiments](https://github.com/eliottcassidy2000/math/commit/95ea1a527e44555e6dd97d2480d103226931181b) provide the analogous question of coloring by an actual interaction graph rather than witness counts. The new exact complete ten-guard example settles a different graph model, not the archived tournament conjecture.
- [Prior small Sierpiński candidate finite-cover bounds](https://github.com/eliottcassidy2000/math/commit/1e3c8b5876bee77fa6f0e4f5fbb1e0c64d363163) already give substantially stronger cover-count lower bounds for five specific candidates by a smooth-order gcd obstruction. This theorem instead controls the *entire* two-rail family of low-budget covers and its first odd-hole geometry. The earlier lower bounds should not be forgotten.
- Hardy's sharp fixed-five-prime pentagon 19/21 phase cost, Parmenides's actual 19-guard witness and Shannon/Weil's all-period fences remain separate achievements for those exact labels. The ten-guard result varies the labels, finding a more economical global odd-hole. The Hall all-digit budget was Hardy's decisive new inspiration for the vastly faster search here.

The next problem is not simply pushing another guard count: characterize the ten-guard order/phase orbit algebra without enumeration and ask whether the two-hit chromatic number four ever occurs on three CRT axes. A smaller Sierpiński/Riesel number must have >=11 guards if it has a finite cover at all.
