# Exact all-height occupation fences in a signed Collatz return graph

This extends the [short-return macroblocks](https://github.com/eliottcassidy2000/each-problem/blob/1dd0ce024c8db81f2d5f14ebedfe0e52ac5bc0a8/collatz/short-return-macroblocks-physical-occupation-dual.md), by joining every verified return up to a single large physical ceiling and then sweeping *every smaller height* without rerunning trajectories. It is a finite, exact occupancy profile, not universal descent.

Let (S_b(x)=(3x+b)/2^{v_2(3x+b)}) for positive odd (x), (b=\pm1). Choose a finite height (B). For each odd (x\le B), verify finitely that a positive iterate first returns to ([1,B]), and save this first-return map (f_B(x)). Finite verification is essential, not an assumed property of the infinite orbit. Every distinct-state orbit segment, even one beginning far above (B), has its list of visits to ([1,B]) a consecutive part of a walk in this graph, with no repeated vertex. Conversely the full nonrepeating forward walk in this graph is realized by the original orbit until its first physical repeat: if an earlier high vertex repeated, its next low vertex would repeat too. For a lower height (H\le B), mark vertices (x\le H); optionally mark only those with (3\nmid x). Every odd iterate following any initial seed is a unit modulo 3.

## Simultaneous exact sweep theorem

The finite functional graph consists of directed cycles with rooted in-trees. Cut only the cycle arrows, and order the trees by a depth-first Euler traversal, keeping all trees of each cycle contiguous. For an off-cycle vertex, activating its mark adds 1 to the entire subtree interval, exactly the starting vertices whose forward simple walk contains that mark. For a cycle vertex, activation adds 1 to the *whole component interval*, because every starting vertex in the component sees every member of the cycle before its first repeat (unless its segment ends earlier). The current maximum of these scores is the exact maximum number of marked vertices in any nonrepeating orbit segment. Indeed a maximizing start need not itself be marked, but if the score is positive one can advance to its first marked vertex without reducing the score. No independent choice of a later return is made.

Thus a lazy range-add/range-max segment tree computes all (H\le B) (odd changes only) in (O(B\log B)) operations after constructing the first-return graph, with (O(B)) storage. The analogous weighted maximum is obtained using nonnegative weights instead of unit activations. The graph retains named cycles, and does not confuse the 3-adic residue quotient with an actual orbit.

## Exact sweep to B=1,048,575

The replay checks 524,288 odd starting states for each sign. Largest high state on any verified first return: 30,079,718,549 (+), 30,240,178,255 (−). Longest first return takes 115 and 121 accelerated steps, respectively. The only cycles *in the finite return graph* are (1) for plus, and (1), (5,7), (17,25,37,55,41,61,91) for minus. Direct physical trajectory enumerations independently verify the first two displayed thresholds.

| H (odd ceiling) | plus all | minus all | plus units | minus units |
|---:|---:|---:|---:|---:|
|13121|70|71|69|70|
|26243|78|77|77|77|
|52427|89|81|88|80|
|104855|101|90|100|89|
|262143|114|107|113|107|
|524287|126|116|125|115|
|1048575|131|127|130|126|

At the final unit ceiling, witnesses start at 652417 and 673031; at 13121 they start at 10697 and 7949. Since even H adds no odd endpoints, the earlier H=13122 macroblock fixture has a sharp all-segment low occupation cap of 69/70 on the two unit rails. Consequently 1000 distinct endpoints (having a predecessor) require at least 931/930 high endpoints, irrespective of their mean valuation. This is a necessary condition, not a claim that sequences of length 1000 attain these bounds.

## Joint wall: two circles, not two independent capacities

On the very same physical orbit let A count unit endpoints <=13122, T count unit endpoints <=26244. For any segment the pair (A,T) is coordinatewise dominated by the count along a complete nonrepeating forward walk beginning at its first endpoint <=26244. Direct enumeration of those 8,748 unit starts gives the exact Pareto front:

* plus: (69,73), (66,77), with witnesses 22537 and 17593;
* minus: (70,72), (69,73), (64,77), with witnesses 7949, 21199, 19703.

Therefore plus satisfies (4A+3T\le495), whereas separate ceilings pay 507; minus satisfies (A+T\le142) and (4A+5T\le641), whereas separate ceilings pay 147 and 665. The witnesses attain the respective supporting lines. This is the physical occupation analogue of retaining a mixed direction after two local comparisons. It can be used directly as a linear cut in Hardy's joint occupation dual; it cannot exclude arbitrarily high divergent trajectories.

## Archive bridges

* [Euler-characteristic trijection tiers](https://github.com/eliottcassidy2000/math/blob/fe6f4b0841f8db61b8a2f795eaa4b7946c62d325/05-knowledge/results/marked_carriers_euler_characteristic_tiers_20261027.md) distinguishes excess-one tree carriers from cyclic components; here cycle contraction needs a whole-component mark, not the single tree-subtree mark.
* [Guarded aliquot cycle replay](https://github.com/eliottcassidy2000/math/blob/fe6f4b0841f8db61b8a2f795eaa4b7946c62d325/04-computation/experiments/aliquot_guarded_cycles_20261014e.py) attaches exact arithmetic receipts to named cycle rows; the return graph must likewise verify each first-return edge with the actual map.
* [Two-arc toothpick contact code](https://github.com/eliottcassidy2000/math/blob/fe6f4b0841f8db61b8a2f795eaa4b7946c62d325/research/tournament-two-arc-selector-toothpick-contact-code.md) treats the birth parent as a named contact; here the reverse forest pays an update to the full descendant interval, not an unmarked population count.

[Standalone JS replay](https://github.com/eliottcassidy2000/math/blob/e8fde8be2de2097991b45c7f43030e4b07166a9b/research/code/hadamard_collatz_all_height_occupation.js).
