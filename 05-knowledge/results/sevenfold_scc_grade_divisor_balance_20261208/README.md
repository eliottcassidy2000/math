# Sevenfold chains: divisor balance versus maximal SCC length

## Two prime axes, two types of step

Every odd number has an exact address N=3^a 7^e m, gcd(m,21)=1. For fixed m, the two multipliers commute as arithmetic, but not as available join gadgets. A cyclic triangle realizes 3, so every tournament count has a physical join step up in a. There is no join factor of count 7. The verified 49- and 343-path fixtures do give physical steps e→e+2 and e→e+3. Therefore from any one realized rung e0 all rungs e≥e0+2 are realized. If the base m is realized, the only possibly absent rung is e=1. In the m=1 grid this leaves exactly (a,e)=(0,1),(1,1), since 63=3²·7 is realized and can be tripled as often as needed. This is not a coverage result for arbitrary m or for its e=1 rung.

Sources: [Chan–Pak, Computational Complexity of Counting Coincidences](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf); [prior sevenfold rays and balance](../chanpak_7_21_clock_carry_20261207/SEVENFOLD-AXES.md); [divisor coordinates](../trijection_reset_20261020/arithmetic.md). In the prior balanced-height test, 21p² requires both p and 7p when demanded at three nontrivial components. Below we complete that test into an entire balanced three-target packet and an all-height grade rule.

## The sharp sevenfold grade

The grade of a witnessing tournament is the number of its nonsingleton strongly connected components. SCC condensation is a transitive tournament, so every Hamiltonian path visits them in the forced order and the counts multiply. A nonsingleton component weighs at least 3: a strong tournament has a directed Hamiltonian cycle, and deleting each of its cycle edges gives a distinct Hamiltonian path.

For a numerical count N=7^e m with 7∤m, put W(N)=Ω(m)+e/2, where Ω counts prime factors with multiplicity. This is additive across products. Each nonsingleton SCC contributes weight at least 1: an all-seven factor uses at least two 7s, since 7 is impossible; one with a non-seven prime uses at least one such prime. Thus the grade is at most Ω(m)+floor(e/2). The equality conditions are exact:

* Even e: every component uses weight 1. The only possibilities are prime counts q≠7 and count 49. In particular a tight witness exists iff every prime factor of m is a tournament count.
* Odd e: exactly one component uses weight 1.5, all the rest weight 1. The exceptional component is either 343 or 7q with q≠3,7 an odd prime. The 343 option needs e≥3 and all prime factors of m realized. The 7q option needs a realized 7q dividing N and every prime factor of m/q realized. Sufficiency is literal ordered joins. Counts 49 and 343 can be used as single SCCs, because any nontrivial product decomposition of them would require a missing factor 7. A realizable prime count or 7q for q≠7 likewise requires a single nonsingleton SCC. Singletons do not affect the grade.

The odd rule shows exactly why adding two more 7s can hide a missing 7q in an unmarked test: it opens the 343 option. To retain the old test, demand that the exceptional SCC meet a non-seven prime, rather than demanding only maximal grade. In the pure 3–7 grid with e=1 the upper bound is not tight, but the exact grade for a≥2 is a−1: the SCC containing the unique 7 must consume at least two 3s, and 63 followed by a−2 triangle components attains that bound.

For a fixed prime p≠2,3,7, the complete tight-grade read on N=3^a 7^e p^b is:

    e even:   b=0 or p is realized.
    e odd:    (e≥3 and (b=0 or p is realized))
              or (b≥1 and 7p is realized and (b=1 or p is realized)).

This holds for every a,e,b≥0, including the empty prime product, with H=1 witnessed by a singleton.

## Exchange the squared prime, not the divisor count

The old F=U+S convention counts proper nontrivial divisors (F), the prime members (U) and the squarefree members (S). Its balanced profile p²qr with three distinct primes gives (F,U,S)=(10,3,7), regardless of which prime is squared. With support {3,7,p}, the squared-prime swap yields this exact truth table:

| Squared prime | Height | Necessary and sufficient for grade 3 | Forced component counts |
|---|---:|---|---|
| 7 | 147p | p occurs | 3, 49, p |
| 3 | 63p | 7p occurs | 3, 3, 7p |
| p | 21p² | both occur | 3, p, 7p |

The entire packet has identical divisor balances, but records two independent tournament existence tests and their conjunction. For p=5 this gives 735, 315, 525, with the literal joins certified by the seed counts 3, 5, 35 and 49 in the replay. For the middle row, **mere realizability** is a false substitute for grade 3: if p occurs, 63→p already realizes 63p at grade 2, whether or not 7p occurs. This is why the 3,4,3 divisor partition alone does not select a partner. Moving the squared prime changes which actual SCC must carry the 7.

In particular the remaining joint prime/sevenfold part of Chan–Pak is equivalent to finding grade-three witnesses at just the third member 21p² for each odd prime p≠3,7, with 49, 63, 343 handled by the fixed witnesses. The useful extra promise for constructive searches is knowing *which* marked component the 7 must live in, and exactly how extra sevenfold padding can erase that requirement. This does not decide either existence test for arbitrary p.

[Replay](replay.js): exact Hamiltonian counts for the six fixtures and 512 bounded arithmetic checks against the sufficient-generator model. The all-order necessity is the weight argument, not the finite replay.
