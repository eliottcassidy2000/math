# Degree 57, the eleven-cycle and the changing Fibonacci coordinate

**OPEN.** Existence of a diameter-two Moore graph of degree 57 remains undecided here. The strongest result is a restriction on **every** candidate, including a candidate with trivial automorphism group. No assignment of phases, regular group action, or order-11 symmetry is assumed.

## What the graph forces

**CONDITIONAL on existence, using a FINITE-EXACT group exclusion.** Fix any vertex. There are 57 branches of 56 leaves and a perfect matching between every pair of branches. Following matchings around a closed walk of branches permutes the 56 leaves over the starting branch.

1. [Every root gives the alternating or symmetric group](HOLONOMY.md). The [earlier primitive classification](../moore57_primitive_holonomy_20261207/README.md) left two small Gewirtz cases. A parity identity for the whole matching system and two exhaustive compatibility bounds now exclude both. This does not classify sharp sets in the full Gewirtz group in isolation.
2. [Any two whole branches](TWO.md) or [any 30 unordered matchings](ROBUST.md) may be omitted and the remaining transports still contain $A_{56}$. The two results use different arguments and do not claim simultaneous deletion.
3. [One fixed leaf suffices](PENTAGONS.md). Reading the 83,160 pentagons through that leaf in the leaf graph generates $A_{55}$ or $S_{55}$ on the other leaves of its branch. Any 19 of those pentagons may be dropped. Thus any prescribed 11-cycle fixing the other 44 is a word of matching transports. For each assignment of five groups of eleven, at least 20 individual pentagons disrupt it.
4. [Actual induced eleven-cycles](CYCLES.md) give an independent meaning to these slots. Any fixed induced eight-edge path has between 44 and 52 induced eleven-cycle completions. They support exactly four disjoint groups of eleven with independent rotations, and matching words can induce every permutation of the completions. In the full graph the pointwise path stabilizer has order dividing 50. The choice of four groups is free. On each completed polygon the path itself specifies the origin and direction.
5. [One pentagon's boundary](JORDAN.md) is a different permutation on 55 letters. The number of its cycles with length divisible by 11 is half the rank drop between powers two and three of $56I-R-R^2$ on either the 3- or the 7-primary space of the remote adjacency $R$ modulo 11. An exact test of 19,754 color configurations sharpens the possible Jordan block sizes. A word realizing a rotation in item 3 does not prescribe this boundary permutation.

The next unresolved question is whether the sharp lists of direct and two-step transports can coexist with their **shared factors** in the two remaining groups. The factor through branch $k$ is constrained to be $P_{ik}P_{kj}$ for every pair $i,j$. Arbitrary lists or independent choices of torus labelings lose that constraint. In particular the failure of an invariant partition only rules out constructions requiring that partition.

## What the arithmetic explains

* [Two metric cycles and the level-11 form](TORUS.md). The kernel $(2j,j)/11$ has the natural shortest step $\pm1$. The Fibonacci change $FP^{-1}$ matches it with the shortest-step cycle in the order-11 subgroup of the 55-point kernel. The square of the multiplier 8 generates the five square steps. Their tournament operator $R$ on contrasts satisfies $R^2+R+3I=0$, the prime-3 polynomial of the [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/).
* [The index calculation](TORUS.md#the-resulting-quotient-is-exactly-the-next-fibonacci-factor). Identify each square step with its Fibonacci image and impose the same relations after applying $R$. The quotient is cyclic of order 71, the next [orbit factor after 5 and 11](../catalan_moore_fibonacci_20261227/ORBIT.md). On it $R=56$ and $I+R=57$. The [integer edge weights from paired floors](../../../research/torus-eleven-cycle.md) recover $2R+I$ by first differences, giving $113$ modulo 71. On 55 slots the arithmetic operations span 50 dimensions of contrasts. The full pentagon action spans all 54.
* [The 88 window and integer counts](DIGITS.md). The only reflected formal degrees in the entire tripled family are 31 and 57. The former fails the eigenvalue multiplicity test. The joint recurrence zeros at indices $18+110j$ fail to lift modulo 121. The three prime floor totals are $270,225,630$ at 11. Equating the middle total to the spectral discriminant selects 57 uniquely among degrees greater than two, conditional on making that identification.
* [The parent $(1,11)$ and the discriminant $-23$](SWITCHES.md). The three parent sums at 23 are principal norms, while none of the three products is represented by any of the three reduced forms. All three forms occur as scaled norms of integral contrasts from the 23-letter tournament. The note also treats the two Fibonacci switches, binary-plane ranks, twin-prime flanks, Pythagorean triples and constructibility.

## Reproduction

From this directory run the following commands. The group check compiles C++17 in a temporary directory. The arithmetic uses only the Python standard library. The last three commands use the environment described in [the Jordan proof](JORDAN.md#reproduction-and-remaining-boundary).

```sh
python3 -B check_gewirtz.py
python3 -B check_arithmetic.py
OPENBLAS_NUM_THREADS=1 python3 -B jordan.py
python3 -B witnesses.py
python3 -B double.py
```

Recorded outputs for the [group](check_gewirtz.out), [arithmetic](check_arithmetic.out) and [boundary tests](jordan.out) accompany the proofs. The computations check finite reductions. They do not search all graphs on 3,250 vertices.
