# All four direct XOR checks: exact fixed and adaptive fault frontier

Kaczynski, 2026-12-21. Extend [Euler's added XOR checksum](./euler-gilbreath-row238-xor-checksum-two-lies.md) and the [eight-physical-read budget](./gilbreath-row238-joint-height-pin-robust-probe-budget.md). The useful abstract code is a two-dimensional quotient of a three-bit cube. Price the entire optional affine bank: four direct independent non-coordinate checks, no physical reread. This is a conditional finite design on the known eight coarse histories; it does not assert that those four checks are already implemented by additional prime observations.

The height bit is f=(1−a)(b xor c), with positive set {001,010}. The nonzero differences between opposite labels are precisely
```
D=F2³ \ {000,011}.
```
Thus f factors through the quotient by <011>; the three nonzero quotient checks are a, b xor c, a xor b xor c. Each covers four of the six opposite-label difference rows. The other four linear forms cover three of six.

Use the six raw positions (two independent copies of a,b,c), the two height cells (two copies of f), and optional checks a xor b, a xor c, b xor c, a xor b xor c, one physical read each. All direct XOR checks must read the underlying three choices, not possibly corrupted raw replies. Complements give the same distance.

## 1. Exact fixed-bank frontier

For a bank with h height reads and linear counts n_l, the minimum opposite-label distance is
```
d = h + min_{v∈D} Σ_l n_l (l·v).
```
The minimum cost for d=1,2,3,4,5,6,7 is
```
1, 2, 4, 5, 8, 9, 12.
```
Distance d certifies t lies and e erasures iff d>2t+e. In particular with the whole optional bank, two lies cost eight reads, two lies plus one erasure cost nine, and three lies cost twelve. Four lies are impossible.

Proof. If there are M linear reads, the total coverage of the six difference rows is at most 3M+min(M,4), because the quotient checks have available counts (2,1,1) and every other read covers three rows. The obvious quotient-only banks attain the first four costs (two direct heights, then b xor c and a xor b xor c, then one a). For distance five, h=2 is needed at any putative cost≤7 by this coverage bound. Five linear reads cannot supply minimum three: with four quotient and one outside read, one quotient difference has coverage two before the outside read, and the outside read hits only one of its two representatives. With three quotient and two outside reads, the total coverage is exactly 18, so all six rows must have coverage three. This would require the two outside reads to hit opposite representatives in each of the three quotient pairs: their difference linear form would be one on all three nonzero quotient directions, impossible. Fewer quotient reads fail total coverage. Six linear reads suffice: b,c and the four non-coordinate forms, together with two heights (direct check of six rows). For distance six, the coverage bound requires seven linear reads with h=2; all seven distinct linear forms attain it. For distance seven, the full bank attains seven, with each singleton raw direction tight. Omitting any linear read loses a singleton row, and omitting a height loses all singleton rows. Thus all twelve required.

## 2. Exact adaptive frontier

The same candidate-mask recurrence from the earlier proof handles all eight physical types, capacities (2,2,2,1,1,1,1,2). With t wrong replies and e known erasures, minimizing the worst number of attempted reads gives:
```
t=0, e=0..6:   1, 2, 4, 5, 7, 8, 9
t=1, e=0..4:   4, 5, 7, 9, 10
t=2, e=0..2:   8, 9, 11
t=3, e=0:      12
```
Other pairs are infeasible by the full-bank distance seven: the same corrupted full transcript can have opposite label witnesses if 2t+e≥7.

Replay details: state (remaining count of each type, masks S_i for exact mismatch counts i=0..t, remaining erasures e). For queried bit with truthful mask M, update S_i=(S_i∩M)∪(S_(i−1)\M), with S_-1 empty (use complemented M for a zero reply); known erasure consumes query but leaves all masks. Stop when the union has one label; recurse minimax over distinct physical types. The t=2,e=2 case used 55,531 nonterminal memoized states with branch-and-bound; exact value 11, one below fixed. The t=3,e=0 case used 20,643 states and requires all twelve.

The distance geometry is sharper than generic Hamming bounds here: 011 is the single nonzero translation invisible to the output. The three quotient checks are the edges of the two-bit XOR triangle; the remaining four distinguish the representatives of those quotient edges. This links the [K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [finite Reedout/physical distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [Mumford three-probe integral rank](./hodge-mumford-all-normalized-crossed-probes-sharp-three-read-budget.md): extra labels matter precisely when a coarse quotient can't certify the intended relation. No prime adjacency or stronger apex statement is implied.
