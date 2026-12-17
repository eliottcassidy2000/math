# Noisy certification of the quartic switch: fixed and adaptive budgets

The [eight-intercept certificate](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) has eight disjoint owner-witness classes of 15 phases each. A witness for an owner also catches its paired opposite request. Every legal marking passes every test, while an illegal marking contains at least one of the twelve minimal obstructions.

Suppose up to e answers are wrong and up to s are erased, and a phase modulo 2145 cannot be read twice. Then the exact worst-case read budgets for **legal versus illegal** are
```
fixed:     8(2e+s+1)
adaptive:  8(e+1)+e+s.
```
These apply when 2e+s+1<=15; above that, no strategy can guarantee a decision from the allowed phases. Thus one wrong answer costs 24 fixed reads or 17 adaptive reads. With one erasure and no errors it costs 16 fixed or 9 adaptive. There are exactly binom(15,2e+s+1)^8 optimum unordered fixed banks.

## Fixed tests

The all-pass transcript is the legal word. A marking consisting of just one owner conflict fails only on that owner's witness class, and nowhere else. Distinguishing two fixed transcripts under e substitutions and s erasures needs distance at least 2e+s+1. The eight disjoint classes therefore each need that many reads. Taking that many in each class also detects the opposite requests, since each such conflict fails on its paired owner witnesses. Every larger illegal marking fails at least the tests failing for any minimal conflict it contains, by monotonicity. Optimal banks use only those witnesses, with the stated independent choices.

If 2e+s>=15, a legal marking and a minimal owner conflict admit indistinguishable answers even on the entire phase set: erase up to s of the 15 different coordinates and split the remaining discrepancies between the two allowed error budgets. This also rules out adaptive strategies.

## Adaptive upper and lower

Process the owner classes, stopping in a class after e+1 reported passes. Declare illegal immediately after e+1 reported failures in total. If all eight classes finish, declare legal. A legal marking can never incur e+1 failures. For an illegal marking at least one entire owner class consists of genuine failures, so that class cannot attain e+1 reported passes; this includes an opposite-request conflict. On a legal-decision transcript the number of failures is at most e; on an illegal-decision transcript at most 8(e+1)−1 passes have been used, followed by the (e+1)-st failure. In both cases the total is at most 8(e+1)+e+s. No individual class needs more than 2e+s+1 distinct readings before stopping.

For the lower bound, consider a deterministic guaranteed strategy (fix any random seed if a worst-case guarantee is required). Erase the first s queries, then answer pass until immediately before the last owner class obtains its (e+1)-st nonerased pass on the all-pass path. This point must exist: otherwise a minimal conflict at an under-read owner could fake all its passes using at most e wrong readings. At this point the other seven owners already have at least e+1 passes each, and the chosen last owner has exactly e. From then on, give failures on the next e queries that witness that last owner, and passes elsewhere. Until those e failures have been provided and one additional owner pass is obtained, both histories remain possible: the legal history pays for at most e failures and the minimal owner conflict pays for only its e passes. In particular queries testing an opposite request alone do not help against this adversary. Counting the erased queries, the seven completed classes, and the last owner’s e initial passes, e failures, and one final pass gives the lower bound.

The phase incidence needed is already checked by the eight-intercept replay. These are fault budgets for a finite modular test, not statements about prime observations at the Gilbreath wall.
