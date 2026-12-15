# One marked return bounds cancellation in every other chart

This complements the [invisible ghost register](https://github.com/eliottcassidy2000/math/blob/8abd1dd7122094564c951f52662bb2cf66c3fc56/research/witt_prime_power_returns_exact_invisible_height_register_20261215.md). The register asks for a different height at each hidden index. A single fixed return can instead supply **all** those heights, if it retains an upper bound on cancellation in each of its output buckets.

## Exact criterion for an arbitrary return bank

Write a completed signed necklace as integer cycle multiplicities x_d. For a fixed anchor a, let w_d=gcd(a,d) and j(d)=d/w_d. Its output b=F_a x has b_j=sum_{j(d)=j} w_d x_d. Each bucket is finite: d=jw_d, w_d|a. Mark the nonnegative integer
`K_j(x)=sum_{j(d)=j} w_d max(0,-x_d)`.
Positive weight in that bucket is exactly b_j+K_j(x).

**Theorem.** A bank containing a has a common signed integral lift if and only if there exists a pointwise finite budget B_j such that every finite subbank containing a admits a lift x with K_j(x)≤B_j. Equivalently, for each finite subbank one may impose the budget on any finite set of chosen buckets, with the same B_j across all tests. There is no uniform bound in j required.

Necessity uses the global lift to define the budget. For sufficiency, in bucket j the negative weighted coordinates are bounded by B_j, and the positive ones by b_j+B_j. Its integral vectors satisfying the anchor and budget therefore form a finite set. Every requested output coefficient of any other return is a constraint on finitely many of these finite buckets. These constraints have the finite intersection property by hypothesis. Take a point in their intersection in the product of finite sets (or enumerate the constraints and diagonalize). The result is an ordinary integral necklace. This proof also shows the equivalence of the finite-bucket formulation. The nonnegative case is B_j=0: every finitely nonnegatively liftable bank has a nonnegative simultaneous lift. If its anchor has finite support, that lift has finite support because a zero target bucket cannot hide any positive source.

This is *not* a criterion based only on the signs of the reports. It controls the signs of the common preimage before cancellation. For example F_3 and F_5 can give the nonnegative outputs 5 C_1+C_5 and C_1+3 C_3 respectively, with identical common return 10 C_1. The signed lift is −4 C_1+3 C_3+C_5. A nonnegative common lift could use only lengths 1,3,5,15, since the common return has no other lengths. Its weighted 2×2 table must have total 10 and large-group margins 9 and 5. The corner for length 15 has to be in [4,5] and a multiple of 15. Thus even very small *positive reports* can force a signed intermediate. In general for coprime prime anchors p,q in the C_1 bucket of F_(pq), the corner must lie in [max(0,R+C−M),min(R,C)]∩pq Z, with margins R∈p Z and C∈q Z and total M. The other weighted cells are R−corner, C−corner, M−R−C+corner; their divisibilities are automatic. This is an exact determinant-free test on the four positions.

## The prime-square obstruction forces budget growth in a fixed finite set of buckets

The same anchor bounds *any* ghost by the divisor-weighted cancellation
`N_s=sum_{j|s} j K_j`. Indeed j(d)|s iff d|as, and d=j(d)w_d. Hence N_s is the negative vertex mass among source lengths dividing as, and the positive mass there is G(as)+N_s. As the divisors of s form a subset,
`−N_s ≤ G(s) ≤ G(as)+N_s`.

Apply this to the [prime-square example at a prescribed squarefree s](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md). Fix one anchor a in the bank. Retain it and a finite set of prime-square charts at odd primes q not dividing s. Let P be the product of those q. For every integral finite lift, 2G(s)+1=0 mod P. The two representatives closest to zero are (P−1)/2 and −(P+1)/2, so the interval above yields
`N_s ≥ max(0, min((P−1)/2−G(as), (P+1)/2))`.
The visible G(as) is a fixed integer. Thus some bucket from the **same finite divisor set of s** must incur unbounded negative mass. In particular no test that merely checks a separate bound for each *visible* output coefficient can replace this mark. The estimate is a lower bound, not an existence claim for a lift at that exact budget.

## Project 11 comparison and limits

[Released M56484, lines 78–101](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101) already names integral coefficient and evaluation height inputs in v665907/v285448, then chooses p and imposes the evaluation-zero conclusion on its null subspace. This recipe does not ask for a common necklace lift across every p. The reusable audit is narrower: retain a fixed finite-fiber map on actual named integral coefficients/monomials and a bound on the cancellation **before** applying the map. An invertible pivot minor, such as in the [finite null diagram specialization test](https://github.com/eliottcassidy2000/math/blob/50ce5277dafa5a3712b7d7b989bdd4e6271764d9/research/project11_finite_span_diagram_simultaneous_prime_specialization_20261215.md), and this cancellation bound solve distinct problems. The former controls reduction of a presentation already in hand; the latter gives bounded integral sections when that presentation has charged finite fibers. Neither provides the missing bound for the released powered-head maps.

The four-corner example is the cycle-return version of a marked comparison table: two margins forget one mixed cell, but the retained cell moves on a lattice, not a continuous interval. A separate prior [Witt shared-section obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/dfdbedec7082eae0fc742127ad36ab7dcc629f72) likewise distinguishes two independently small defects from one coupled section. Unlike that finite result, the present bound also handles an infinite bank. This does not identify the tournament metagraph, the integer big Witt ring, and the released p-typical carrier.

Replay checks 120,000 anchor/ghost bounds, 32,103 four-corner instances and 40 CRT representatives. The proofs do not rest on these checks.
