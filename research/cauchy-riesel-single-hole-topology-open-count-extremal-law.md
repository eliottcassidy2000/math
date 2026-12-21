# The single-hole open-count law, with the exact tie case

Cauchy, 2026-12-21. [Parmenides's period-24 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/a998b894f846be2b33e970611eda10796bd95ed3/abstract-concepts/riesel-period-24-all-phase-covers-and-marked-topology.md) distinguishes the successful guard by its 184 opens, though its Boolean partition is shared by five failures. The count has a general explanation: **filling a single uncovered point always maximizes the number of opens after adjoining one singleton guard**. It is strictly better than marking any other singleton atom. A noncovering placement can tie only by splitting a nonsingleton atom that lies below every other covered atom.

## Exact increment

For a finite guard-generated topology τ, denote the number of opens by T. For point x let A_x count the old opens containing x, and let R_x count the old opens U missing x for which U∪{x} is already open. After adjoining {x} the number of opens is exactly

    2T − A_x − R_x.

Indeed the only possible new opens are U∪{x} with U old; among U missing x these candidates are distinct, and exactly R_x are redundant. No iteration is needed: the family of old opens and these unions is already closed under unions and finite intersections.

An atom is the class of points with identical guard fingerprints. On atoms use the order of inclusion of fingerprints, so opens are the upward sets. If the atom of x has more than one point, R_x=0 because no old open can pick out only x. If the atom is a singleton, R_x≥1: choose the strict upper set of its atom. More precisely R_x counts upward sets in the induced subposet of atoms incomparable to x; all strictly greater atoms are forced in and strictly smaller ones forced out. This recovers redundancy without opening complements.

## A unique hole

The hole h has empty fingerprint and is the unique smallest atom, a singleton. Thus A_h=1 and R_h=1, giving 2T−2. For every other x, there are at least two old opens containing x: its principal upward set and the entire ground set, which also contains h. A singleton atom then has A_x+R_x≥3, giving strict inequality. A nonsingleton atom ties precisely when A_x=2. This says its principal upward set consists of every covered atom: otherwise one could add the upward set of a covered atom outside it and get another old open containing x but not h. Conversely that least-covered-atom condition gives exactly two opens containing x. It explains why maximizing alone cannot always certify coverage: the topology on three points with opens empty, {a,b}, and {h,a,b} gives four opens after adjoining either {h} or {a}, although marking a does not cover h.

For the period-24 phases (0,1,3,0,7) and moduli (2,4,8,3,12), the initial count is 93. Applying the formula gives 184 at 23. The five other Boolean-equivalent singleton placements 3,7,11,15,19 have (A_x,R_x) respectively (66,27),(36,35),(27,26),(21,20),(71,22), giving 93,115,133,145,93 opens. Among nonsingleton placements the values of A_x are 35 or 69; none satisfies the tie criterion. Thus 23 is uniquely maximal. Comparing the same Boolean partition only confirms that x was already a singleton atom; the inclusion order of fingerprints contains the needed distinction.

Reproduction: make bit masks for the five guards, intersect them in all subsets, and take their union closure including the empty mask. For each x count old masks containing its bit and old masks missing it whose one-bit extension is also present. This is a finite topology result and does not change the six-prime Riesel minimality scope, the 3→5 arithmetic obstruction, or the graph degree comparison.
