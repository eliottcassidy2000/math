# A PRIMEGAME-style register for the least decimal lifts

The [decimal reversal note](../decimal_49_94_chanpak_gap_itinerary_20261202/README.md) finds the least address ending in 9 that follows \(r\ge1\) full inverse-greedy returns of the gap cycle \(4\leftrightarrow11\), or \(7\leftrightarrow21\) in heights. It is \(m_r=4+9^rt_r\), with \(t_r=5\) for odd \(r\) and 15 for even \(r\). The following is an exact FRACTRAN realization and a comparison of what the same selector sees in two different sets of fifteen.

## Rewrite the two-state loop, not the prime generator

Conway's [PRIMEGAME](https://gwern.net/doc/cs/computable/1987-conway.pdf) contains \(11/13,13/11\) and \(15/2\); the [prior selector audit](../primegame_variant_selector_automaton_metagraph_20261031.md) distinguishes the printed program from the variant containing \(15/14\). On seed 2 the first legal instruction of the printed program is \(15/2\).

Use the following **new ordered FRACTRAN program** on seed 2:
\[
\left(\frac{297}{13},\frac{39}{11},\frac{15}{2},\frac{39}{1}\right)
=
\left(27\frac{11}{13},\,3\frac{13}{11},\,\frac{15}{2},\,39\right).
\]
The first steps are \(2\to15\to585=13\cdot45\). Subsequently the state for round \(r\) is \(13(m_r-4)\) on odd rounds and \(11(m_r-4)\) on even rounds. Read the answer by dividing out the unique tag and adding 4. This is a register readout, not the pure-power-of-two output convention of PRIMEGAME.

Indeed the displacement \(m_r-4\) changes by a factor of 27 from odd to even, and a factor of 3 from even to odd. The first two instructions implement those multipliers and exchange the tags. The payload has prime support only \(3,5\), so exactly one of the tag instructions applies on every steady step and the lower-priority startup code cannot interfere. Every two steps the untagged displacement grows by \(81\). The tags are not intrinsic: any two distinct primes outside \(\{2,3,5\}\) give the same construction after replacing them consistently, including in the initialization. This is the earlier exact [register-renaming equivariance](../session126_primegame_symmetry_20261031/primegame/fractran/FRACTRAN_PRIME_EXPONENT_REPORT.md), here restricted to a two-state loop with a fixed payload.

## Why 15 is the exact turning point

For fixed \(r\), write \(m=4+9^rt\). The decimal digit and the next ternary decision are jointly encoded by \(t\bmod30\):
\[
t\bmod30\in
\begin{cases}
\{5,15\},& r\text{ odd},\\
\{15,25\},& r\text{ even}.
\end{cases}
\]
Before the ternary test the three candidates are \(5,15,25\). Negation mod 30 swaps 5 and 25 and fixes 15. Thus 15 is the **unique phase-independent residue** and, on even rounds, the least admissible positive coefficient. It is the smallest positive multiple of 3 ending in 5. PRIMEGAME's first instruction produces the same integer \(3\cdot5\), for a different reason: loading one unit into each of its 3 and 5 registers.

In terms of \(m\), the least positive period of this combined accept/reject test is **\(30\cdot9^r\)**. Every accepted \(m\) lies in one class mod \(10\cdot9^r\), so a period must be a multiple of that number. Translation by this smaller modulus rotates the three \(t\)-classes, and a two-element subset of a three-cycle has no nontrivial translation symmetry. Exactly two classes are accepted modulo the least period. This is a concrete precision calculation of the same type as the [earlier FRACTRAN selector precision work](../stability_priority_moduli_20261102/FRACTRAN_PRECISION.md).

## The same test on the Ogg primes and Mazur torsion types

For a prime \(p\), take \(s=p\); for a torsion type \(G\), take \(s=|G|\). Test \(m=4+9^r(5s)\) for each parity of \(r\). An even \(s\) fails the decimal condition. For odd \(s\), residue 0 mod 3 passes both phases, residue 1 passes odd rounds only, and residue 2 passes even rounds only.

| Input | Both phases | Odd rounds only | Even rounds only | Neither |
|---|---|---|---|---|
| [15 Ogg primes](https://doi.org/10.1007/s11139-021-00526-4) | \(3\) | \(7,13,19,31\) | \(5,11,17,23,29,41,47,59,71\) | \(2\) |
| [15 rational torsion types in Mazur's theorem](https://www.numdam.org/item/PMIHES_1977__47__33_0/) | \(C_3,C_9\) | \(C_1,C_7\) | \(C_5\) | the 10 even-order types |

The resulting partitions differ: \((1,4,9,1)\) versus \((2,2,1,10)\). There is no phase-preserving bijection under this particular test; the equal total cardinalities alone were not enough. More structurally, the **primes that actually divide rational elliptic torsion orders** are exactly \(2,3,5,7\), which are the four data-register primes of the original PRIMEGAME (its other six primes label control). All ten PRIMEGAME register primes are Ogg primes, and their five Ogg extras are \(31,41,47,59,71\); the selector distinguishes 31 from the other four. These are exact intersections of named numerical sets. They do not identify supersingularity, rational torsion, and rule eligibility as mathematical properties.

No prime-generation result or new Chan–Pak realization follows from the two-state subprogram. Its purpose is to preserve the exact least-decimal solution, rather than merely detect the same residue.
