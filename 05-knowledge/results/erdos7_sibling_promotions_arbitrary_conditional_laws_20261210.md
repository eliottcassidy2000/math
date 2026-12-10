# Fresh primes can saturate every retained sibling chart without making a cover

December 10, 2026. [Erdős's sibling certificate](erdos7_prime_fiber_certificate_erdos_20261210.md) asks whether bounding simultaneous promotions on the retained base can help exclude odd distinct covers. [Parmenides's single-parent example](https://app.slack.com/archives/C0CR5PHT4LR/p1796890583463289) has promoted mass near one on a single phase, leaving the other phases empty. The same flexibility persists simultaneously on **every** fiber, even conditional on a fixed retained skeleton and any weighting of its finitely many charts.

## Exact conditional construction

Let p be odd, and fix any finite board of odd congruences with distinct moduli. Let M be the p-free part of its lcm, and choose d at least its largest p-depth. After conditioning on y mod M, the retained board covers a fixed subset S_y of the p^d leaves. For each uncovered leaf z at each retained residue y, prescribe a number α_(y,z) in [0,1].

For each pair (y,z) use a separate finite set P_(y,z) of fresh odd primes, none dividing pM, with each prime used in at most one pair. For q in that pool add the single rule combining
    n≡z mod p^d,    n≡y mod M,    n≡0 mod q.
Its modulus is p^d M q, so all new moduli are distinct from one another and from the old moduli. If the retained p-free lcm M is squarefree, every added p-free modulus is squarefree as well.

Condition on y. Leaf z is newly filled exactly when the p-free component is zero mod a prime in its pool, an event of probability
    β_(y,z)=1−∏_(q∈P_(y,z))(1−1/q).
The events for distinct leaves are independent on that same retained residue chart. In particular the conditional probability that the whole p-fiber fills is exactly ∏_(z∉S_y)β_(y,z). More generally each specified subtree has the product probability over its missing leaves; full-fiber events across disjoint subtrees are independent. These are joint formulas on a common held-fixed chart, not separate marginal bounds.

The β's can approximate the α's simultaneously to any accuracy. To see this for 0<α<1, choose fresh primes so large that each −log(1−1/q) is below the desired tolerance, then accumulate these terms up to the first crossing of −log(1−α). The sum diverges over the remaining primes, so the crossing occurs and the overshoot is at most the tolerance. Empty pools give zero, and sufficiently long pools approach one. One can repeat for all the finitely many pairs.

## What this rules out, and what it does not

If the original board leaves anything uncovered, the enlarged board is never a cover. Choose an uncovered retained pair (y,z) and fix the residue 1 at every new prime by CRT. No new rule is activated there and the old board still misses the point. Yet taking every β close to one makes the conditional full-fiber probability as close to one as desired on every chart simultaneously. This holds uniformly over the finite chart set, so any probability weighting depending only on the retained residue y leaves the same near-saturation.

Already d=2 gives this obstruction for any retained p-depth-one board. Thus neither simultaneous marginal saturation nor conditioning on an arbitrary fixed squarefree skeleton, by itself, yields a positive Haar gap for higher-depth sibling promotions. An exact argument must retain some information about the fresh coordinates, or exploit that full covering requires *every* chart, not merely almost all. This is not an example of an odd distinct covering system and does not resolve Erdős #7.
