# Twelve shared guards for the fixed-assignment mod-five prime-square collar

The [density-one prime-root collar transfer](https://github.com/eliottcassidy2000/math/blob/01a1aff0431ea4376d53701b84ce51fb9956a413/research/gilbreath-prime-power-tents-density-one-composite-collars.md) gives every requested displaced label its own guard prime and then adjusts the entrance and translation for each root class. We keep the same (stronger than necessary) fixed-assignment design, but let one guard own several displaced labels. For word 87 and square scale, **exactly twelve distinct extra guard primes** are needed for the two immediate odd neighbors of all fourteen target labels, rather than twenty-eight. This is not a lower bound for covers that can reassign a displaced label to different primes depending on the root or exploit the initially marked wheel. It does not force the remaining gaps composite.

## Shared-guard test and square-class dictionary

Write target labels as L_i = a+2im+2B_i u^2 with B the prefix sums of the half-gap profile. For a guard q>13 and two designated displacements (i,h),(j,g), i<j, solve L_i+h=L_j+g=0 mod q for a,m (a unique pair for each unit u). Set

    A_k = 2[(j−i)(B_k−B_i)−(k−i)(B_j−B_i)],
    D_k = (j−i)h+(k−i)(g−h).

Then (j−i)L_k = A_k u²−D_k. If A_k vanishes mod q, the target survives precisely when D_k does not. If A_k is nonzero and D_k is zero, it always survives. Otherwise it survives for every unit u precisely when D_k/A_k is a quadratic nonresidue. The same prime guards an extra (k,e) for every unit u exactly when A_k=0 and D_k=(j−i)e mod q: there are at least two nonzero square residues. The two displacements at one label cannot share a guard because their difference is 4. A singleton can always get a separate guard by the one-slot argument in the transfer.

Over the rationals, an identically zero pair A_k=D_k is immediately fatal. Away from primes dividing any nonzero A_k,D_k or D_k−(j−i)e, only these rational equalities and the square classes [D_k/A_k] matter. Infinitely many guard primes realize the full generic group iff no odd number of its nonzero tested square classes multiply to the trivial class. Indeed the all-minus assignment extends to a linear functional on the space of square classes precisely under this condition; quadratic reciprocity realizes each character assignment on the independent basis of −1 and finitely many positive primes on a coprime progression, and Dirichlet gives infinitely many primes there. Equivalently this is an affine linear system over F₂. This puts the [archived quadratic-character tournament dictionary](https://github.com/eliottcassidy2000/math/blob/6ec7b662e8097f10545e3485e778e3f4c56f3828/07-reflections/qr-tournament-foundations.md) in a different role: a single character supplies the common admissible profile, rather than one unconstrained sign per test.

## Sharp budget for word 87

Use B=(0,0,0,1,4,10,12,19,21,27,30,31,31,31) and e=±2. The attached replay examines all 364 typed distinct-index pairs. The only exceptional primes above 13 are 17, 19, 23, 31, 41, 53, tested directly. The all-minus square-class test and exceptional-prime census yield 86 generic masks and 3 exceptional prime/mask entries. No mask has size four, and there are exactly six distinct three-slot masks:

    (0−,1−,2−)  (0+,9+,10+)  (3−,4−,13−)
    (3+,5+,7+)  (6−,8−,10−)  (11+,12+,13+).

Here signs denote the displacement ±2. Eleven guards would need all six triples plus five pairs because 6·3+5·2=28, and the six triples are disjoint. In the remaining ten slots, 6+ and 7− are isolated in the pair-compatibility graph. Thus eleven guards cannot work, even when arbitrary primes above 13 are allowed. The explicit twelve-guard assignment below verifies the upper bound without relying on prime existence in a progression:

| Guard | Label and displacement |
| --- | --- |
| 2647 | 6:+2, 13:-2 |
| 1489 | 0:-2, 7:-2 |
| 317 | 5:-2, 8:+2 |
| 1319 | 1:-2, 2:-2 |
| 1103 | 1:+2, 9:-2 |
| 439 | 2:+2, 11:-2 |
| 1607 | 4:+2, 12:-2 |
| 71 | 3:-2, 4:-2 |
| 1511 | 11:+2, 12:+2, 13:+2 |
| 191 | 0:+2, 9:+2, 10:+2 |
| 283 | 6:-2, 8:-2, 10:-2 |
| 307 | 3:+2, 5:+2, 7:+2 |

The replay checks every unit root class for each chosen prime. CRT combines the resulting local choices without discarding a unit root class; the cited density-one transfer then applies with this smaller fixed guard list and any fixed relative excess. The scope is a radius-two collar on the mod-five marked configuration, not a complete composite cover.

Replay: [exact JS certificate](heraclitus_prime_square_collars_reusing_guards_exact_twelve_20261215.js).
