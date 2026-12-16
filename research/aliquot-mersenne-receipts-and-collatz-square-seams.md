# What the 20-step receipt compiler transfers to aliquot maps

## Reverse guards for the dyadic prime-extension lane

Apply the archive's [guarded core compiler](../05-knowledge/results/aliquot_guarded_cycles_20261014e.md) and [dyadic three-cycle frontier](../05-knowledge/results/aliquot_dyadic_frontier_20261014e.md) to *incoming paths*, not only cycles. On the lane n=2^e p with e≥1 and p an odd prime, the first aliquot step is
```
s(n)= (2^e−1)p+2^(e+1)−1 = 1+(2^e−1)(p+2).
```
At a named target y, invert exactly: test 2^e−1 | y−1, then require p_e=(y−1)/(2^e−1)−2 to be an odd prime. The accepted sources n_e=2^e p_e strictly **decrease** with e (write n_e=(y−1)+(y−1)/(2^e−1)−2^(e+1)). The edge descends, is fixed, or ascends according as p_e is greater than, equal to, or less than 2^(e+1)−1. The equality case is the classical even-perfect construction. This is a native factor guard. Further reverse steps can reapply these tests to the actual accepted source; a congruence-only bank may not reselect a composite cofactor.

When y=2^a and a≥2, the arithmetic gate is **e | a**, by the gcd law for Mersenne numbers. If a/e≥3 then p_e≥(2^e)^2+2^e−1>2^(e+1)−1, so any accepted parent there comes down from above y. The ratio a/e=1 gives no prime. Thus there is a smaller parent in this lane **iff a is even and 2^(a/2)−1 is prime**, and that smaller parent is unique: y−2^(a/2). At 64=8², the complete lane has 122→64 and 76→64 coming down, and 56→64 coming up; the respective prime marks are 61,19,7. This is an exact meeting at a square, not a square-sum-graph Hamiltonicity statement. The *square-sum* archive [24/8 marked-port edit](square-sum-marked-21-7-and-24-8-port-edits.md) supplies the design question: which marked arm survives, not merely how many integer labels are present.

Unlike a disjoint-prime dyadic/ternary coverage product in Collatz, these divisions can be nested: the e=4 gate contains the e=2 gate as a necessary condition because 3|15. For a finite bank E the simultaneous arithmetic test is exactly y=1+Lt with L=lcm(2^e−1:e in E). The forms p_e=(L/(2^e−1))t−2 form an admissible prime tuple: use t=0 modulo any odd prime, and t=1 modulo 2. Hence Dickson's conjecture would give arbitrarily many fresh parents in this lane, but the lcm alone is not an unconditional coverage theorem. Even one e gate cannot replace the primality test with a fixed modulus on y: choose an odd prime p and then a sufficiently large odd composite p' congruent to p modulo the proposed period, for example p'=p(1+2T), where T is that period. Both y's have the same residue.

A literal 9/8 false positive explains why the old guard matters. The 24p and 4q cores have n-slopes 3/2 and 3/4, whose product is 9/8. But s(24p)=36p+60 makes q=9p+15 composite for every allowed p. Reversing the two cores fails even integrality since s(4p)=3p+7 is 1 mod 3 and cannot be a multiple of 24. No aliquot 9/8 orbit follows from these two slopes.

## The signed triple reads one transition, not the full ascent

For the plus Collatz schedule 110, shift x by +5. The return multiplies x+5 by 9/8, and along the growing shadow x=8^k m−5, after j legal blocks x_j+5=9^j 8^(k−j)m. The original [ordered signed triple archive](../05-knowledge/results/mod9_vortex_solfeggio_marked_carry_20261208/README.md) has (−1,5,−7)=(8,5,2) mod 9 and multiplication by 4 cycles those entries. After the first block the actual phase cycle is 4→2→8→4 mod 9 (odd shortcut, odd shortcut, even). Exactly one directed edge agrees with the archived triangle, 2→8. In particular the old phase 5 is never seen within a full post-launch 110 block, so it cannot mark the spill. For two seeds at identical k, after j blocks the valuation of their difference gains exactly 2j relative to the launch parameter difference, by the displayed formula. This is a precision loss on reducing the output; terminal equality mod 9 does not assert a fresh reverse path. Compare the two-sided [first-hit frontier](collatz-after-ascent-signed-joins-ferrers-boundary.md).

## A square-root port test in the mod-19 wedge

Suppose aligned modulus sizes have N=2M±19 and M=19h≥209. Put L=lcm(M,N)=19h(2h±1). For a named product on the shared board, equality of the table entries means its product lies in [qL,qL+M) for some nonnegative integer q. This follows by subtracting the common remainder; conversely such an interval gives the same least residue in both tables.

In the centered wedge diagonal (a,a), 1≤a≤(M−1)/2 for the odd moduli here, only q=0,1,2 are possible. Each of q=1,2 has **one or two** actual diagonal square ports, at the integers in
```
[sqrt(qL), sqrt(qL+M)).
```
Indeed for M≥209 the upper endpoint is within the wedge ceiling on both signs, and the interval length M/(sqrt(qL+M)+sqrt(qL)) is strictly between 1 and 2 (the extremal bounds occur using the largest N at q=2 and the smallest N at q=1 respectively). For the plus sign keep h odd when M is required odd; this is already implicit on the marked rail. The same computation applies to the minus sign.

Across increasing h in any fixed arithmetic progression compatible with odd table sizes, the two extra-port indicators have asymptotically independent frequencies. Their two-port probabilities are sqrt(38)/4−1 and sqrt(19)/4−1. To see this, the square-root starts are h sqrt(38q)±sqrt(38q)/4+O(1/h), and the limiting interval lengths are 19/(2 sqrt(38q)). The geometric sums for every nonzero integer frequency vector tend to zero because 1,sqrt(38),sqrt(76) are rationally independent; interval boundaries have measure zero. This is independence **across allowable table sizes**, not along the time variable of one orbit. It finds two forced square layers and the distribution of their extra ports, without mistaking any of the ports for an orbit vertex.
