# An isolated hot gap at the edge: mod 105 caps it, mod 15 does not

**Sharp finite wheel result.** Take a normalized-gap cone whose first raw gap is H≥4 and whose remaining raw gaps are all at most three. At wheel 105, H=4 can survive at height two or more only through depth **15**; it is binary from depth **16**. In wheel 15, the same single H=4 gap can instead leave height **3 forever**, despite the rest of the tape being normalized-cap-three. This distinguishes cooling an entire capped cone from splicing in even one uncapped input at its edge. It is not a cap bound for interior hot gaps, multiple hot gaps, or the prime-3 anchor.

## Exact sparse-source automaton

By the [mod-15 cap-three handoff](https://github.com/eliottcassidy2000/math/commit/59139f4b07e78635515f7afa9e98729deb2088f5), write the right-hand background's consecutive depth apices d_t; then d_t is binary for t≥4. The hot left apex unfolds as x_0=H and x_(t+1)=|x_t−d_t|. Read the first four raw background gaps exactly to compute d_0,...,d_3 and x_4. If x_4≤1 it cannot get hot again. Otherwise the count of subsequent ones that can be tolerated while x remains hot is x_4−2.

The parity-only chart becomes exact for the background **after** this initial magnitude read. Let b_i be the parity of the i-th background raw gap. Pascal gives d_t mod 2 = XOR_(i submask of t) b_i. The finite subset transform is its own inverse (every proper interval of submasks has even size in its square), so a proposed bit d_t determines the next raw parity
```
             b_t = d_t XOR (XOR of earlier d_i at i submask of t).
```
For b_t=0 the next normalized raw gap is 0 or 2; for b_t=1 it is 1 or 3. This is the actual set of allowed raw values, not an independence or parity-only assumption. Update the physical residue by twice that gap plus two and reject nonunits. Track only the past indices at which d_i parity is one, the remaining budget, and the set of possible terminal residues. The first four driver bits originate in the literal folds; thereafter binary 1 costs one, 0 costs zero. For each index-set/budget pair, union of its terminal residues is exact because every future transition depends on no other past feature. Keeping one parent per residue cell reconstructs a witness.

The following entries are the first depth at which **all** admissible cones of this shape have binary apex, with a genuine wheel witness one depth earlier:

| Initial hot normalized gap H | wheel 105 | wheel 1155 | wheel 15015 |
|---:|---:|---:|---:|
| 4 | 16 | 16 | 16 |
| 5 | 27 | 23 | 23 |
| 6 | 35 | 24 | 23 |
| 7 | 38 | 32 | 28 |
| 8 | 39 | 34 | 28 |
| 9 | 38 | 36 | 26 |
| 10 | 41 | 38 | 34 |
| 11 | 44 | 41 | 38 |
| 12 | 41 | 39 | 37 |

For H=4 and wheel 105 there is exactly one live index-set/budget state at depth 15 and none at 16. One sharp residue witness starts at 1 mod 105 with normalized gaps
```
         4, 0,1,0,1, 2,3,2,1,2,3,2,2,2,1,2 .
```
The replay checks admissibility and the hot apex at the last nonempty depth for every table entry. It also checks the genuine consecutive-prime witness at start **348421** in a finite sieve through 20 million: normalized gaps (4,0,1,2,3,2,1,0) give apex 3 at depth seven, the latest H=4 occurrence in that specified search. The deeper sharp wheel bound is not an unconditional assertion of actual-prime realization. [Replay](https://github.com/eliottcassidy2000/math/commit/07679d5d9286506beadcdd298e02dddc2bb1edac).

## Why the smaller wheel fails even for one hot input

Start at residue 1 modulo 15, take the normalized hot gap 4, then background
```
        0,1,0,1, (2,3,2,1,0,1) repeated forever .
```
After the initial hot gap and the four displayed background gaps the endpoint is at residue 8 modulo 15. The six-gap cycle walks through 14,7,13,2,4 and back to 8, always units. The background raw parity alternates 0,1, so its boundary driver begins (0,1,0,0), and from depth four the driver is binary by the cap-three theorem and even by Pascal. It is therefore identically zero from depth two onward. The initial height four falls to three and stays there forever. An individual local four-vertex XOR relation does not permit replacing that measured extended driver by a count of isolated small gaps. The extra prime 7 removes this obstruction, as the exact residue automaton proves.

The next splice test is two-sided: if the hot gap lies strictly inside a cone, the apex is a two-dimensional recurrence fed by the two one-sided hot edges. Edge cooling alone does not pay every internal path. A useful extension would track the signed shared comparison history while transferring the binary budgets from both sides, rather than pasting the one-sided cap into the interior.
