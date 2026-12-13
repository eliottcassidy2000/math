# A203069: exact adaptive collar-probe budgets at two and three primes

This is a finite CRT probability model, not an asymptotic for prime tuples. Draw a surviving residue independently at every prime as in the [named-collar law](shannon_a203069_collars_negative_dependence_20261213.md). Call p−36 collar A and p−34 collar B. A probe queries one previously unused prime and, from its residue, reports A, B or neither. We want both hits within a worst-case budget of k probes. Seeing the full residue rather than its hit label cannot help except as private randomization, because unused prime coordinates are independent and their laws are fixed. Compare the [fixed-menu result](https://github.com/eliottcassidy2000/math/commit/7d37e28afe555d8930c6b52dc89a056b224d9d94).

The exact optima are **10/63 for two probes** and **61/252 for three probes**. In particular the three-probe optimum improves on the best fixed-menu 7/36 by exactly 1/21.

## Probe table and one remaining target

Primes 2,3,5,7 never hit. At 11 either hit has probability 1/3. At 13 only B is available, probability 1/3. At 17 only A is available, probability 1/7. At 19 either has probability 1/8. At 23 only A is available, probability 1/12. At every q≥29 both are available, with per-hit probability 1/(q−11) ≤ 1/18. These facts follow by counting the surviving residues after deleting the eleven core roots. In particular 11 then 17 are the best two for A, while 11 and 13 tie for B. If only one target remains, take the available primes with highest hit probabilities: there is only a single all-fail branch, and its failure probability is the product of the corresponding failure probabilities.

## Two probes

First 11, then 13 on an A hit and 17 on a B hit, gives (1/3)(1/3+1/7)=10/63. With any other first prime, a B-only opener contributes at most (1/3)(1/3), an A-only opener at most (1/7)(1/3), and a dual opener at most (1/8)(2/3); all are smaller.

Two useful restricted versions follow by the same first-probe comparison. Without prime 11, the optimum is 5/84: start at 19 and then use 13 or 17 according to the missing target. A single-target opener can do at most 1/21, and a later dual opener can do at most (1/18)(1/3+1/7). Without prime 13, the optimum is 5/56: start at 11 and use 19 for B or 17 for A. An A-only opener can do at most 1/21, and a dual opener other than 11 can do at most 1/12. There is no remaining B-only opener.

## Three probes

* Start at 11. After A, use 13,19 for a B success probability of 5/12. After B, use 17,19 for an A success probability of 1/4. After neither, use the no-11 two-probe optimum 5/84. The result is (5/12+1/4+5/84)/3=61/252.
* Start at 13. After B, 11 and 17 give 3/7 for A. After neither, use the no-13 optimum 5/56. The overall result is 17/84, smaller.
* Start at an A-only prime. The chance of A is at most 1/7. The B-only task is at most 5/9; the task of hitting both with two probes is at most 10/63. Thus the total is at most (1/7)(5/9)+(6/7)(10/63)=95/441 < 61/252.
* Start at another dual prime with per-hit probability t≤1/8. After A or B the two-probe upper bounds are 5/9 and 3/7 respectively; after neither the two-probe bound is 10/63. Therefore the result is at most t(5/9+3/7)+(1−2t)(10/63) ≤ 61/252. Prime 19 attains equality: after either hit both best remaining probes are available, and after neither the unrestricted two-probe strategy never needs 19.
* Starting at a zero-hit prime cannot improve on the two-probe optimum.

The two optimal openers at budget three are consequently 11 and 19, with different second-stage policies. This decision tree gains by spending the last probe on the missing named collar instead of applying a predetermined menu.

## All budgets and exact decisions through ten

For budget k it suffices to keep the k strongest dual primes and 13,17,23. An online domination argument handles availability across branches: assign each requested dual prime to the weakest unused retained dual prime at least as strong. For each realized sequence of at most k distinct requests, the sorted top k dominate its sorted demands, so an assignment exists. In a feasible matching one can exchange the current match for the weakest sufficient supply without hurting any later match. Thus this online assignment succeeds on every branch. Thin a real hit by requested divided by assigned strength, preserving the simulated outcome law and never inventing a certificate. This proves finite reduction, in agreement with [Weil's independent result](https://github.com/eliottcassidy2000/math/commit/7fd5fd64c2732f0b75ff21ce527349c9d56c4812).

Exact Bellman recursion: on remaining bank S, use denominator D(S), the product of its local probability denominators. On a trial prime q in S with weights (a,b,c) for left,right,neither, add a times the left child numerator, b times the right child numerator, and c times the miss child numerator, all over D(S). Every child has remaining set S−q. Maximize this integer over q, with terminal numerator D(S) for two certificates and zero on expiry otherwise.

| Budget | Exact optimum | Optimal openers within the retained bank |
|---:|---:|---|
| 2 | 10/63 | 11 |
| 3 | 61/252 | 11, 19 |
| 4 | 47/162 | 11, 19 |
| 5 | 14647/45360 | 11, 19 |
| 6 | 824297/2358720 | 11, 19, 29 |
| 7 | 2016667/5443200 | 11, 19, 29, 31 |
| 8 | 33821891/87091200 | 11, 19, 29, 31, 37 |
| 9 | 1176812561/2911334400 | 11, 19, 29, 31, 37, 41 |
| 10 | 5840221613/13974405120 | 11, 19, 29, 31, 37, 41, 43 |
