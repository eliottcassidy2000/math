# Reverse wall budgets factor the five-bit Gilbreath certificate

This is a dual to the [forward binary tail](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md) and complementary to [local coalescence of alternative reads](https://github.com/eliottcassidy2000/math/blob/6b6dc7b90cf2a4f28fef2a8e7e82c203d7b74e3c/research/littlewood-gilbreath-toll-repair-coalescence-and-six-million-minimum-banks.md). Coalescence lets several banks share the same *input* to the tail. Reverse budgets let banks with **different** inputs reuse the same tail.

At the first binary row R take the true row g and the half-slack h=(f−g)/2 from the truncated upper recurrence with a chosen bank. Down either edge a path spends one half-unit iff its bit rises from 0 to 1. For each vertex x in the binary tail, define L(x) as the cheapest ascent cost to reach **any** leading-column vertex before the finite tape ends. A wall vertex has L=0 and one may stop there; an interior vertex takes the minimum over its available successors y of L(y)+[g(x)<g(y)]. This is a backward shortest-path induction over the finite directed triangle, with no use of bank contents. Thus the binary tail certifies the chosen bank iff
```
h(x) <= L(x) at every x in row R.
```
Shallow wall entries before R are checked separately. This is exact for the upper recurrence: a strictly larger half-slack survives along a cheapest path, and if none does then every upper wall entry is binary.

The binary rows do not need to be stored. In the true normalized array, parity evolves by XOR of neighbors *even before it becomes binary*. Its leftmost bit at depth d is the submask-parity transform of the initial raw parity word: XOR the entries at indices j subset d, by the binomial law in characteristic two. All these bits are found in O(n log n). To recover a previous binary row from its successor XOR row, use the known bit at the left and prefix XOR; a 64-bit shift-XOR ladder does the inverse per word. Threshold planes for the predicate L<s then update with a Boolean OR of two channels, shifting the resource index by one on the ascent mask. With H the largest uncorrected half-slack at row R, this costs O(H n²/w+n log n) word work once, with O(n+Hn/w) words of memory (w=64 in the code). A new repair bank needs only its shallow recurrence and one scan of row R.

[Executable reverse replay](https://github.com/eliottcassidy2000/math/blob/773d8755b8364aaf4ea30e3bdfc0b5893c354820/research/code/gilbreath-five-bit-reverse-wall-budget.c). At horizon 6,526,798 its 12 eight-read banks all have zero surviving boundary starts, independently verifying the finite forward classification. At horizon 7,000,000 all 36 nine-read banks for the 6,526,799 repair menu have exactly 36 failing starts at binary row 130. This is not a wall-endpoint count. At horizon 6,536,003, adding only (31,224638) to each of the 12 size-11 banks leaves exactly two failing starts per bank. The first is column 224578 at depth 130.

## Two further exact changes in the minimum bank

Let F be Littlewood's canonical fourteen-read bank:
```sh
F="3 77276 3 77275 3 96682 3 96683 1 112703 3 152064 7 209984 1 218231 31 224638 31 224639 31 224640 31 224642 31 224643 31 224644"
```

At 6,538,507 the singleton (31,224645)=32 is compulsory, as in the prior result. With this singleton restored, the same endpoint has a second witness, with precisely these three still-underpaid tolls: (31,224633)=32, (28,224637)=32, and (23,224639)=35. Each of the three options, combined with the singleton, works through 6,539,371, the prime immediately before 6,539,387. Thus the minimum jumps directly from 14 to 16, with exactly 12×3=36 minimum banks over that interval.

The three new choices produce different shallow rows but coalesce at depth 109. A local comparison on top-row columns [224400,224950), with the seven common depth-31 reads marked through 224645, suffices: the union of the forward influence cones stays in the computed domain through depth 109. The older interchangeable A, B, C groups have disjoint shallower cones and can still be swapped independently.

At 6,539,387 a 16-read bank choosing (28,224637) leaves a single unpaid toll, (31,224633)=32. A different 16-read bank choosing (31,224633) leaves the singleton (31,224650)=32. Both coordinates are therefore compulsory for *any* bank at this endpoint. For a witness produced under a reference bank, a different bank that avoids its unpaid tolls cannot lower its score: along that path the other tolls are already exact. The former three-way clause is absorbed by its now compulsory first option. Even after those two singleton reads, a third witness exposes the disjoint three-way clause (31,224651)=33, (29,224653)=33, or (27,224655)=34. These three alternatives coalesce at row 78 with the compulsory reads already present. Thus the lower bound is 18, not 17. The three candidate additions all first fail at 6,553,909, with a singleton at (31,224632)=32. Therefore through prime **6,553,903** the minimum is **18 reads**, with **36 optimal banks**: the 12 earlier A×B×C choices and one of the three new options. At 6,553,909 the new singleton forces at least 19; sufficiency there is not asserted.

Forward replay using the [original checker](https://github.com/eliottcassidy2000/math/blob/40b3e212813d0974d1926a563197d4934d07600a/research/code/gilbreath-five-bit-binary-tail.c):
```sh
./toll 10000000 $F
./toll 10000000 $F 31 224645
./toll 10000000 $F 31 224645 31 224633
./toll 10000000 $F 31 224645 28 224637
./toll 10000000 $F 31 224645 23 224639
./toll 10000000 $F 31 224645 31 224633 31 224650
./toll 10000000 $F 31 224645 31 224633 31 224650 31 224651
```

The 18-read window has **24 candidate flags**: 14 compulsory values and four disjoint OR clauses of sizes 2,3,2,3. On this displayed menu the monotone pass set has (2²−1)(2³−1)(2²−1)(2³−1)=441 elements. This odd size rules out a nonzero translation period; every nonzero difference occurs between a passing and a failing assignment. Hence a fixed linear readout that classifies all assignments needs a binary [n,24,3] code to correct one wrong reply. The Hamming bound forces n≥29, and a shortened Hamming code attains 29. Even noiseless adaptive XOR classification needs 24 queries in the worst case, since accepting affine leaves partition an odd set and at least one has dimension zero. This counts candidate restore flags, not raw prime-tape measurements.

Neither a finite ascent budget nor an exact minimum read bank proves the infinite wall. The reverse sweep makes finite tests reusable and isolates the unresolved issue: in true prime data, control the entering half-slack compared with the cheapest ever path to the wall.
