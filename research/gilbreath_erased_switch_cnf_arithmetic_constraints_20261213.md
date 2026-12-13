# Arbitrary Boolean clauses on dynamically erased Gilbreath switches

The [tree criterion](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) tests whether every setting passes each wheel. The [shared-choice atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/6ea386ede1549ef376c1945695b071c2aa63b280) shows that separate existential acceptance is weaker. Here the distinction holds even when *every switch is physically erased from the entire first difference row*. The gap cap is allowed to grow.

A single explicit switch is
   
    0,4,{6|10},12,16,750,1620,3570,3780,3990,4200.

Both settings have identical first-difference row 1,2,1,365,68,540,870,0,0. The 6 setting fails exactly p=7, the 10 setting exactly p=11; both pass every other prime. At 7 the fixed points leave only 6 missing; at 11 they leave only 10 missing. This supplies a genuine dynamically erased instance of incompatible local witnesses; the earlier residue-only example did not require this geometry.

## Realizing arbitrary formulas

Given a CNF formula with m variables, discard tautological clauses and repeated literals. For every variable use one box whose offsets are 0,4,{6|10},12,16. Translating a box by any even base preserves its erasure rule: normalized gaps 1021 and 1201 have the same first-difference row even across their boundaries. Take its binary choice as the variable.

Choose a distinct odd prime p_c>17(m+1) for each clause c. Modulo p_c, assign each variable appearing there its own 17-residue interval; reserve a separate 17-residue interval for all variables outside the clause. Place their boxes at the starts of these intervals. For each appearing variable mark as *missing* the candidate residue of its **falsifying** assignment for that clause. These residues are distinct, no other variable can hit them, and none is occupied by fixed box labels. Add a block of at most p_max fixed fillers. For clause prime p_c give the fillers residues covering the entire complement of the missing set, padding at any permitted residue. For an empty clause this covers every class regardless of switches, as required.

For all non-clause primes up to the total label count N=5m+p_max, set every box base and every filler to zero modulo p. The union chart {0,4,6,10,12,16} misses a residue at all those primes: check 2,3,5, and p≥7 is automatic by cardinality. For clause primes use the prescribed bases and fillers. CRT chooses one base per box and one offset per filler; increase by the joint modulus to place the boxes and then the fillers in strictly increasing, disjoint order. The modulus includes 2, so labels can all be taken even. Primes larger than N miss a class automatically. For a formula with no clauses any aligned admissible bank suffices.

At each clause prime a switch setting fills every residue if and only if it falsifies *all* literals of that clause. Thus a setting is simultaneously admissible if and only if it satisfies the given formula. Meanwhile the entire first-difference row is identical for all settings: each switch is erased inside its box and the first and last normalized gaps of a box are unchanged across settings, so the bridges do not interfere. This does not construct actual consecutive primes without a prime-tuple hypothesis and is not a theorem at fixed raw gap cap. It says that when the problem is selecting one common source, the arithmetic data can carry arbitrary Boolean constraints even if the dynamical observer retains no switch information.
