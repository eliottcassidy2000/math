# Switch-local guards are equivalent to a separately covered background

The [mod-30030 three-variable frontier](./littlewood-gilbreath-mod30030-three-variable-guard-frontier.md) distinguishes a globally coordinated cover from a cover whose fixed guards handle the whole shared background. It also determines the exact price of making each variable prime a **local actuator**: its residue may depend on only its own switch, not on the other two.

## Locality lemma

Consider any full binary switch cube. The fixed primes always use their common residues. Suppose each variable prime depends on a different single switch, and use exactly the number of variable primes as there are switches. Assume each variable prime is always assigned to guard its own omitted hole and the two possible omitted holes are distinct modulo it.

Then the fixed guards **must** cover every common hole. Otherwise take a common hole x not covered by any fixed guard. For each variable prime, at most one of its two choices can cover x, since its two own-hole residues are distinct. Choose independently the opposite switch value for each variable prime. The resulting word is present in the full cube and x is uncovered, a contradiction. This uses the full cube, not just an even-parity half, and is the same local-versus-joint distinction as in [the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A06.

## Converse for the actual 12/18 template

The mandatory retained sites are 0,30,60,90,102. The switch pairs have options (12,18),(42,48),(72,78). For each optional site, every nonzero difference to any other site in this union has prime factors at most 13. This is a direct check from the eleven numbers (the largest such difference is 90). Therefore at every allowed variable prime p≥17 the two choices differ, neither can touch a different switch's site or a mandatory site, and every prime works at every switch. If a chosen triple admits a fixed background cover, *every* bijection from its three primes to the three switches yields a valid dedicated cover.

Thus for every one of the sixteen eligible phases and each cutoff, a three-prime switch-local cover exists **exactly** when Littlewood's separate-background column passes. In particular, with no nonlocal coordination, **11309 is the unique phase attaining cap 59**; the coordinated co-winner **21011 needs cap 61**. The latter's cap-59 witness necessarily changes which prime guards which switch as the word varies. Phase 8999 also needs 61 under locality, despite the unrestricted per-mask cap of 47.

Independent count at cap 59: there are 164 admissible unordered local triples at phase 11309 (984 after assigning the switches) and zero at 21011. At cap 61 there are respectively 220 and 209. Reproduce by running the published search with separate=true and counting its qualifying triples; the factor six follows from the converse, not a search convention.

This concerns CRT compositeness covers of the holes, not primality of the retained positions. Its main distinction is a concrete one: fixing all shared guards is weaker than requiring the remaining guards to be switch-local.
