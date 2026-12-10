# Carmichael is an exact first-gap problem on odd preimages

This is an equivalent reformulation of the open [Carmichael totient target](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient), not a proof. It removes every 2-adic level except the first one above the minimum. The seminar's [terminal-budget discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796891343887639) motivated distinguishing new configurations from already available ones at a fixed local budget.

## Exact count on each doubling ray

Fix u odd. For j≥0 let b_j(u) count odd positive m with φ(m)=2^j u, including m=1 where appropriate. Write A(v) for the number of all preimages of v. For a≥0,

    A(2^a u) = Σ_{0≤j≤a} b_j(u) + b_a(u).

Indeed each odd preimage with j≤a gives exactly one even preimage of 2^a u, by multiplying it by 2^(a−j+1). This accounts for every even preimage by its odd part. Exactly b_a(u) further preimages are odd.

If the ray is nonempty, write a₀=min{j:b_j(u)>0}. At a=a₀ there are already 2b_(a₀)(u) preimages. At a=a₀+1 the count is b_(a₀)(u)+2b_(a₀+1)(u). Once two odd parts are available they persist as distinct even preimages at every larger level. Consequently:

* A unique preimage exists somewhere on this ray iff b_(a₀)(u)=1 and b_(a₀+1)(u)=0.
* In that case its first possible level is exactly a₀+1, and the unique preimage there is four times the unique odd minimizer.
* Equivalently, list odd m with odd part of φ(m) equal to u, ordered by the cost v₂(φ(m)), with repetitions of cost allowed. The conjecture says that the second cost exists and exceeds the first by **at most one** on every nonempty ray.

Thus it suffices to show two distinct odd parts at the first available budget plus one, without proving anything separately at higher budgets. For u=5, the sole minimum is m=11 (cost 1), since an odd integer with φ=10 has exactly one odd prime factor and the prime must satisfy p−1|10. The odd m=25 (cost 2) fills the next slot. For u=3, the odd m=7 and 9 already tie at cost 1. A bound on the number of available configurations without the first-cost threshold does not settle the conjecture.

## Widening the first-gap switch

For any odd m put c(m)=v₂(φ(m)). Then

    c(m) = Σ_{p|m} v₂(p−1).

It depends only on the prime support. For a fixed candidate odd support, the odd part u of φ(m) fixes each exponent uniquely by taking all odd valuations. Thus the first-gap problem is an optimization problem on supports; exponent profiling is not a separate search.

Let m be a minimizer with no distinct odd configuration of cost at most c(m)+1. If q is an odd prime and the odd part d of q−1 divides m/rad(m) and v₂(q−1)=1, then q²|m. If absent, the switch m→mq/d supplies a distinct odd configuration at cost +1. If q occurs exactly once and d is supported on primes of m other than q, the switch m→(m/q)d lowers cost by 1, contradicting minimality. The support condition in the second case is automatic from d|m/rad(m) and q∤d. More generally the same removal argument excludes an exponent-one q whenever the odd part of q−1 has its primes in the rest of the support, with arbitrary v₂(q−1).

For q=3 the insertion is always available unless 3 is present, and removal is available at exponent one. One obtains 3²|m, then 7²|m and 43²|m by applying the rule with d=3 and 21. If v₃(m)=2 and 13 is absent, replace 9 by 13: the odd parts of φ(9)=6 and φ(13)=12 are equal and the budget rises by one. At exponent one, 13 could instead be removed and 3 boosted. This recovers the familiar initial branches of [Ford's presentation of the Carmichael–Klee forcing method, §7.3](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf) from exact first-gap optimization. The [incoming-prime ledger](carmichael_totient_exchange_forest_20261210.md) supplies more general multi-exchange tests within the same one-unit budget.

## A limitation for a fixed collection of exchange primes

No finite, fixed list of allowed changed primes can certify every minimizer by a within-list exchange just from squarefulness. For any list P, take an odd squareful m containing every odd prime in P. A changed support confined to P can only delete primes. Its largest removed prime p retains at least one unit of odd valuation from its own original exponent, and no incoming q−1 can absorb it. Thus no different odd configuration on the same ray is obtainable by such a list. This is only a restriction on that method: m is not asserted to be a minimizer. A real proof must either exclude the listed situation using minimality or find moves that generate new primes from the actual support, with cost at most one.

Next proof target: bound the first gap in a support class without first assuming a bounded prime universe, or isolate a property of minimum-cost supports allowing genuinely uniform moves.
