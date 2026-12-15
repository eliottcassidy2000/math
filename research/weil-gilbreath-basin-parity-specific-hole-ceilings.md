# The first two oversized folds determine the two mod-4 hole ceilings

Start with the [right-edge inverse basin](https://github.com/eliottcassidy2000/each-problem/blob/fb2c97d89a49cb79567296e3825b6f35b44d973f/gilbreath/right-edge-hole-distance-and-frozen-ceiling.md) of an apex-one prefix. Use half-gap units, start S={0,1}, and as the right edge is read backward apply a fold of center a by replacing S with (a+S) union (a−(S intersect [0,a])). Let B be the running ceiling before a fold, and B_final the final one. The full gap is twice its half-gap.

## Exact per-class certificate

For r=1,2, find the **first** fold with a−B≥r and record its pre-fold ceiling B_r, or mark it absent. Then the largest rejected half-gap of parity B_final−r below or at B_final is exactly

    B_final − (2 B_r + r).

If the corresponding fold is absent, there is no rejected half-gap in that class. In particular a candidate g within range is accepted if its matching fold is absent or if g is strictly above the corresponding highest rejection. This includes lower candidates in a fully protected class, which the highest-hole test without a marked class cannot certify.

**Proof.** Write D={B−s: 0≤s≤B and s rejected}. Under a fold old deficits are unchanged. The newborn deficits split into disjoint kinds:

    reflections 2B−d for d in D with 1≤B−d≤a,
    seeds [2B+1, B+a] when a>B.

The first kind comes from a negative-branch request s≤B with d=B−s; the second comes from s>B. Reflections preserve parity, and new deficits exceed the old ceiling. Hence the first appearance of a given deficit parity must be a seed: odd first appears at overshoot ≥1, even at overshoot ≥2. In each case its minimal seed is 2B_r+r. Later folds cannot make a smaller deficit of that parity. Subtract it from the final ceiling to get the assertion.

Thus if max(a−B)≤0 the whole basin is complete. If max(a−B)=1 exactly one parity class is complete, namely the class of the ceiling itself. If max(a−B)≥2 neither entire class is complete (counting gap zero). In ordinary gaps these are the two even classes modulo four. This does not say that every gap in the unprotected class fails.

## Prime-labeled replay

Replayed the [earlier omission census](https://github.com/eliottcassidy2000/math/blob/1229e439be2a27f44e74a7565c8dd2e1b4338f6e/research/gilbreath-omission-basin-internal-gap-holes.md), allowing one or two omissions among the first 32 positive prime indices in the 289-prime table through 1879. For each recovered apex-one prefix, a full reverse scan computes ceilings and maximum overshoot, and direct set inversion checks the fractured sets. There were 42 fractured prefixes: 34 had maximum excess one, 6 had excess two and 2 had excess three. Of the ten misses by the actual next gap when it lay within the ceiling, seven occurred in the one-excess case, all in the unprotected class. The protected class nevertheless need not contain the actual next gap after an omission.

For omitted 23 and 41 at endpoint 43 the half-gap ceiling is 11. The first overshoot has preceding ceiling 1 and no overshoot reaches two. All odd half-gaps through 11 are protected. The actual half-gap 2 is even, and is a separate rejection below the even-class top hole 8. This is why the certificate must remember the candidate's class, and also why class alone still cannot decide an unprotected candidate.

Replay recipe: sieve the first 289 primes. For each omission pair (u,v) with 1≤u≤v≤32, stream the other primes through the right-edge difference update, counting u=v as a single omission. After index v, for each apex-one edge initialize B=1 and E=0; scan the interior of that edge backward and set E=max(E,a−B), B=B+a, where a is the stored interior entry divided by two. For E>0, build the exact inverse sets and group all missing g≤B by parity of B−g. Compare the highest member of each group with the appropriate first-overshoot formula. The unchanged genuine prefix and an altered tape with omissions are different carriers.

The [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) motivates tracking the class in a moving address; [the exact deficit reflection](https://github.com/eliottcassidy2000/math/blob/7b67f70b3e2f0d5e09a3e2bf3b814c94afee805e/research/ramanujan_gilbreath_deficit_reflection_and_first_hole.md) is still the right method below the parity-specific ceiling; [the genuine-prime baseline](https://github.com/eliottcassidy2000/math/blob/9d4a548cfbf10a818a4cdb055a0606a78aa871db/research/gilbreath-actual-right-edge-basin-and-parity-bound.md) separates finite verified prefixes from the missing uniform bound. This does not obtain a uniform prime-gap, parity-run, or odd-prime divisibility estimate.
