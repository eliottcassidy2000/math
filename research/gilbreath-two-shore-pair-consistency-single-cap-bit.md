# One cap bit and a joint pair chart certify all 8192 Gilbreath half-gaps

Combine the previous [one-anchor mod-8 depth-64 certificate](gilbreath-one-anchor-depth-64-diamond-certificate.md), [shared diamond parity hull](gilbreath-growing-shared-diamond-parity-certificate.md), and [marked polynomial wall tensor](gilbreath-arithmetic-tensor-wall-patch-rank-and-divisor-gluing.md). Instead of the independent interval/cell bounds, maintain an exact joint domain on **two adjacent addresses**. Overlap with the next pair, not only the shape of the diamond, is retained. The new certificate uses a single *cap bit* on one raw half-gap, not a prime-position anchor, and no exact magnitudes of other gaps.

## Data and result
Take the first N=8192 half-gaps of consecutive odd primes beginning at 3. Supply their cap 36 and their situated lower residue chart modulo 8 through depth 64. The true maximum half-gap is 36, and depth 64 is the first fully binary row (row 63 still has one entry equal to 2). Supply also the single statement
```
the third half-gap, starting from the third gap position of the tape, is <10.
```
Its supplied residue is 2 modulo 8, so this cap bit selects value 2; no exact value of the first or second half-gap or prime cut position need be supplied.

Every nonnegative integer tape satisfying these same coarse lower-chart values, positive top gaps bounded by 36, and the single cap bit has all its leftmost half-gap entries through row 64 ≤1 and its entire row 64 binary. Since every subsequent absolute difference of bits is a bit, this certifies the original prime-2 leading wall through the whole 8192-gap cone. This is a robust finite statement for all compatible magnitudes, not a proof that infinite consecutive primes have a usable chart or cap.

## Exact pair-tensor propagation
For each row r and adjacent positions i,i+1, keep P_(r,i) a subset of the Cartesian product of their legal values (each value lies in 0..36 with the given mod-8 residue, top positive). Initially take the full product; optionally impose the cap bit on the named top address. There are at most five candidates per address, so each pair fits in a 25-bit mask.

Iterate to a fixed point:
1. For adjacent P_(r,i),P_(r,i+1), retain only pairs whose shared middle value has a partner in the other pair.
2. For each diamond, use the **same** triple (a,b,c), not independent row projections: if (a,b) belongs to P_(r,i), (b,c) belongs to P_(r,i+1), and (|a−b|,|b−c|) belongs to P_(r+1,i), retain these three indicated pairs. Delete every pair in any of those domains with no such common triple.
3. Revisit the neighbors of any changed domain; all deletions are monotone, so the order of reaching the fixed point is immaterial.

Every genuine compatible integer tape satisfies all three pair incidences at every diamond. Its pairs are never deleted in either rule, which proves soundness of the final certificate (no independence assumption, and not a claim that every survivor jointly realizes an entire tape). The output upper bound of a cell is its largest coordinate among its adjacent-pair domain.

## Outcomes and sharp distinction in supplied raw read
At chart depth 64 and cap 36, the individual-gate arc-consistency filter (keeping only single-cell domains) already certifies the row 64 reset with modulus 8 but leaves 31 early wall cells uncertified without anchors. The paired filter reduces this to five:
```
extra supplied raw readings     bad wall cells     bad reset cells
none                             5                  0
first half-gap exact             4                  0
second half-gap exact            5                  0
third half-gap <10               0                  0
first three half-gaps exact      0                  0
```
The five no-anchor wall upper bounds at indexes r=0..4 are 33,32,33,33,9. A first-gap read alone leaves indices 1..4 with bounds 16,33,33,9. Thus the useful bit is on the **third** source coordinate, not the earliest one. The successful pair propagation processed 895,629 pair visits and made 1,150,632 monotone domain reductions. A later comparison using *bidirectional exact single-gate arc consistency* (not just the forward interval hull) also certifies the whole wall with the same third cap bit, with 2,022,173 gate visits. Thus retaining pairs improves the **unanchored** wall (31 potential failures down to five) and reduces visits for this pinned certificate, but the cap-bit input budget is also attainable by the exact single-gate filter. Neither result claims an optimum against all verifiers. This is a new alternate certificate to the earlier exact prime-11-at-cut-3 anchor, which implies all first three gap values. The present read requires merely one inequality bit on the third gap; it also keeps the exact shared pair relation rather than representing each branch by its separate hull.

## Reproducible finite algorithm
The following pseudocode is sufficient for direct replay (the implementation uses bitmasks and an event queue).
```
primes = sieve(120000), omit 2
row[0] = differences(primes[0:8193])/2
for r=1..64:
    row[r] = abs(adjacent signed differences of row[r-1])
for each cell (r,i):
    D[r,i] = {v in 0..36 : v == row[r,i] (mod 8)}
    if r==0: remove v=0
D[0,2] = D[0,2] ∩ [1,9]
for each adjacent pair: P = D_left × D_right
repeat until no deletion:
    for each adjacent pair of pair domains:
        intersect their middle-coordinate projections
        restrict both domains accordingly
    for each diamond with pair domains P,Q,R:
        good = {(a,b,c): (a,b) in P, (b,c) in Q,
                           (abs(a-b),abs(b-c)) in R}
        P &= {(a,b): (a,b,c) in good}
        Q &= {(b,c): (a,b,c) in good}
        R &= {(abs(a-b),abs(b-c)): (a,b,c) in good}
assert all left coordinates through row64 are <=1
assert all coordinates of row64 are <=1
```
All five runs above used the identical lower chart and cap and differ only in the indicated extra top domain restriction.

## Arithmetic tensor geometry transfer
The earlier formal wall generating-function tensor classifies linear relations among independently supplied higher-bit signs. This pair tensor uses a **different, stronger semantic restriction**: the same lower-height comparison must be realizable by a common integer middle value. A reciprocal diamond of two reads is a three-slot tensor contraction with the middle coordinate shared, exactly the kind of mixed gluing that shortest-path or marginal rank cannot certify. The tournament two-perspective comparison needs the same named vertex value on both faces; the Ferrers staircase carries the surviving adjacent domains; the Recamán first-hit distinction explains why the third raw cap is more useful than the first. This is a concrete improvement in the input needed for a finite robust proof, not an unconditional infinite height bound.
