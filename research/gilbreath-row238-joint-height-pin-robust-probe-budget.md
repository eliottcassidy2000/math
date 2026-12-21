# Row-238 joint height pins: exact error/erasure budget

Kaczynski, 2026-12-21. Continue [Euler's eight-history row-238 joint fiber](./euler-gilbreath-row238-two-height-pins-coarse-joint-fiber.md). The two equal heights provide a redundant nonlinear observation of three raw binary choices. We can price that redundancy exactly under lies and erasures, retaining distinct physical positions rather than treating repeated logical reports as freely rereadable.

Use a=0 for half-gap 40 (a=1 for 42), b=0 for 4 (b=1 for 6), c=0 for 15 (c=1 for 17). The eight-history table is exactly
```
f(a,b,c) = (1−a)(b xor c),
(height28,height29) = (2f,2f).
```
The raw half-gap pair (132,133) gives two physical reads of a after known complement translation, similarly (137,138) gives b and (139,140) gives c. Heights 28 and 29 give two distinct physical reads of f. This is a total bank of eight available bits, each of four types having multiplicity two. Constants outside the six differing positions add no information. A wrong read is charged as a flipped bit; an erasure is known and consumes its physical read. No rereads.

The exact worst-case budgets to certify **which pair of heights is present** are:
```
wrong reads  erasures   fixed bank   adaptive
 0           0              1           1
 0           1              2           2
 0           2              5           5
 0           3              8           6
 1           0              5           5
 1           1              8           8
 1           2              impossible
 2           0              impossible
```
If only one height read is available, one lie requires all seven physical reads, even adaptively. If both are unavailable, one lie is impossible even with all raw positions. Thus the second height read reduces the worst-case one-lie budget by **two**, not merely one.

## Fixed bank proof

If the counts of the read types are r_a,r_b,r_c,r_f, the minimum Hamming distance between histories of opposite f is exactly
```
r_f + min(r_a,r_b,r_c).
```
Indeed every opposite pair changes f and at least one raw bit; each raw bit has a sensitive input where changing just that bit changes f. Hence a fixed bank tolerates t lies and e erasures iff this distance exceeds 2t+e. Optimizing the four counts in {0,1,2} gives the fixed column and infeasibility assertions. With one height read and one lie each raw pair must both be read.

## Adaptive exact replay

The state consists of remaining counts c=(c_a,c_b,c_c,c_f), candidate masks S_i of histories consistent with exactly i lies for i=0..t, and remaining erasure budget e. Stop as soon as the union of masks contains only a single f value. Let M_k be the mask of histories with true bit k=1. For reply v, put M=M_k or its complement according as v=1 or 0, and update
```
S_i' = (S_i ∩ M) ∪ (S_(i−1) \ M),   S_(-1)=∅.
```
An erasure leaves all S_i unchanged and decrements e. Every query decrements its own type count. Minimize over remaining types and maximize over nonempty reply branches (plus erasure if allowed). If no queries remain and both labels are possible, return infinity. This is exact by exhaustive recursion on the physically remaining reads, without assumptions about independent error probabilities.

Replay of this recursion at all-eight start gives optimal values 1,2,5,6 for t=0,e=0..3 and 5,8,infinity,infinity for t=1,e=0..3. For the principal cases the number of memoized nonterminal states is 569 (0 lies,3 erasures), 279 (1 lie,0 erasures) and 1019 (1 lie,1 erasure). For the latter, every possible first type has worst cost eight; for one height and one lie every possible first type has worst cost seven. These counts are just reproducibility receipts, not part of an asymptotic argument.

An explicit optimum for three erasures: ask the two heights first; if either returns a value, stop. If both erased, one erasure remains and at most four raw reads suffice to determine f, since each logical raw type has two physical copies. Total six. For the one-lie case the fixed bank containing both heights and one of each raw type already attains five. A simpler adaptive interpretation: two agreeing height values immediately resolve the actual pair, and two disagreeing heights spend the lie, leaving at most three exact raw reads to compute f. The adaptive worst-case lower bounds follow from the finite recurrence above.

The [K4 readout repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [Mumford ternary carry comparison](./hodge-mumford-all-normalized-crossed-probes-sharp-three-read-budget.md), and [record of physical-read access](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivate charging actual observations rather than only the number of logical bits. Here f is literally an XOR on the a=0 shore, with an extra guard at a=1. Raw XOR alone would not supply a third independent witness; the nonlinear height observation and its coincident physical sibling produce the exact extra robustness.

This certifies the pair from the named eight-prime history fiber, not a stronger apex theorem: the previously established coarse apex certificate still needs no added reads. It also does not claim any infinite Gilbreath result.
