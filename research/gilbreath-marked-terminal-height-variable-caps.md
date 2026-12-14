# All marked endpoints under variable fold caps

**Proved for selectable caps, not prime supply.** Start with a nontrivial normalized same-parity interval of upper height d. Drivers are arbitrary integers in [0,C_j] at time j. Let t be the first horizon where the unmarked greedy algorithm can merge the interval: at each step use the lesser of the cap and the floor of the midpoint. After t, initialize L=U=1. For each remaining cap C, update simultaneously
```
L' = max(0,L−C),         U' = max(U,C−L).
```
At any horizon before t there is no attainable singleton. After t the exact set of attainable singleton heights is the whole integer interval [L,U]. This works for every marked terminal height, not only zero.

## Proof

A first collapse must send two distinct points at distance two to a common height, since the image of an interval under one fold has at most two preimages per point. Such a collapse necessarily lands at 1, even when the two input heights are translated. The earliest prefix that reaches 1 can imitate any later first collapse by using driver zero until that time and then replaying the later tail. It therefore suffices to propagate the singleton 1 forwards from the earliest collapse. For input x in [L,U] and drivers 0 through C, the attainable output interval has lower endpoint max(0,x−C) and upper endpoint max(x,C−x). The integer outputs for adjacent inputs touch or overlap (each contains its own input by using zero), so the union is the full stated interval.

Before the first collapse, the greedy unmarked procedure attains upper height min_e max(|a−e|,|d−e|)=max(floor(d/2),d−C), with a=d mod 2, while staying normalized. This map is monotone in d. Equivalently, the exact unrestricted greedy theorem gives t. See [Euclid](https://github.com/eliottcassidy2000/math/commit/2bef9078f124a32fe4ad5dae00e10b65c2154e64) and the [two-parity forward algorithm](https://github.com/eliottcassidy2000/math/commit/eaa1d6cb5f0d3e0696648d0fbbe7d4b8e2570c97).

## Exact charge at every feasible marked height

The least total driver charge is d−1 for terminal 1, d for terminal 0, and d+H for any feasible terminal H≥2. For the first-collapse prefix, a driver e can reduce the ceiling by at most e, giving charge at least d−1. The greedy path stays at or below the true midpoint and achieves this with equality, even across changing caps. After the collapse, a path from 1 to H≥2 costs at least H+1: if it visits 0, this follows from the variation bound; otherwise its first increase from 1 to h>1 costs h+1 (the driver must be h+1), and the rest costs at least H−h. For H=0 the tail needs at least one unit. These costs are attainable: use zero until a positive cap, then use 1 to reach zero; a later cap ≥H can now reach H. Or, if the first positive cap is ≥H+1, jump straight from 1 to H. The scalar interval formula shows these are exactly the feasible cases: if A is the first positive remaining cap, the upper endpoint after it is max(1,A−1), and each subsequent cap replaces the upper endpoint by its maximum with that cap. This extends [Weil’s fixed-cap charge result](https://github.com/eliottcassidy2000/math/commit/271dfad7e29affeee0bbef021b9e7e96031e7cb2).

Exhaustive check: d=2,…,20 and four caps in {0,…,5}, comparing the predicted singleton set against enumeration of all operator words at each of 98,496 horizons. The proof has no restriction on horizons/caps.
