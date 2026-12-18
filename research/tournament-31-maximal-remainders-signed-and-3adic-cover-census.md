# Across maximum cyclic remainders, exact-one failure has four depths

Extend the [named three-clock obstruction](./tournament-31-residual-parity-triple-clock-obstruction.md) to all [2232 maximal signature packings](./tournament-31-cyclic-steiner-maxima-census-and-power-pins.md). Use signed coefficients on the remaining **legal** whole translation orbits, and ask for exact pair coverage one. The following are counts over signature packings, not labeled physical banks:

| First local failure | Count | Of these, with the pure directed three-clock signature pattern |
|---|---:|---:|
| Modulo 3 | 1020 | 30 |
| Modulo 9 | 747 | 132 |
| Modulo 27 | 15 | 0 |
| No failure; signed integral coverage exists | 450 | 0 |

The pure clock pattern means every legal remaining signature is XXY, YYZ, or ZZX, or consistently the reverse cycle, where the blocks of distances are the three doubling orbits. It detects only a small part of the exact signed obstruction. In particular the 15 modulus-27 cases pass both lower precisions before failing. All 2232 have the [seven-orbit odd parity repair](./tournament-31-all-maximal-cyclic-packing-parity-remainders.md), and none has a nonnegative integral exact-one repair using legal whole orbits: such a repair would necessarily be a 24th Steiner sheet.

## The finite integral certificate

Let A be the 15-row distance-incidence matrix of the remaining legal orbits, deduplicating repeated columns (this does not change the signed span). Set b to the all-ones column. Although A·x=b may fail over the integers, **3b belongs to the column lattice**, because taking all legal physical residual orbits once uses each distance exactly three times. Thus [b] has order dividing 3, and there can be no obstruction at primes other than 3.

The [standalone GNU C++17 replay](tournament-31-maximal-remainders-signed-and-3adic-cover-census-replay.cpp) enumerates all maximal signature packings. For each it checks A·x=b at successive 3-adic precisions by unit elimination. When the residual matrix contains only multiples of 3, its residual right-hand side must also be divisible by 3. If it is, divide that residual system and modulus by 3; otherwise no solution exists. This implements exactly the congruence conditions and needs no numerical tolerance.

To certify the integral conclusion for the 450 passing cases, a modulus of 3^8 is enough. Every rank-r nonzero minor has absolute value at most 3^(r/2)≤3^(15/2)<3^8 by Hadamard's determinant inequality (columns have Euclidean norm ≤√3). Thus no positive Smith factor has 3-adic exponent eight. Passing at 3^8 implies every 3-primary divisibility condition is satisfied. The other primes and free coordinates are already handled by 3b in the lattice; combine these assertions in a Smith basis. This proves membership over Z, not just rational or modular solvability. There are no additional failures above precision 27.

For the clock aggregate itself the equations 2x+z=x+2y=y+2z=5 force x=y=z=5/3. The equations as written are consistent mod 3 but not mod 9 (elimination forces 9x=15). The named packing passes the full per-distance mod-3 test and fails mod 9. Some *other* clock-pattern packings already fail at mod 3 in the finer per-distance matrix. This explains why the aggregate denominator is useful without being a full first-digit census.

The result prices different quantifiers: parity always works, signed integral weights work in 450 layouts, exact-one nonnegative weights never work in the cyclic chart. This is not a result about noncyclic completions.
