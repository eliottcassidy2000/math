# A closed formula for the sum optimum of the two-sign Riesel frontier

This proves the total-hole minima of the [paired-sheet census](./shannon-riesel-critical-wheel-signed-brier-pareto.md) for all three critical cases without the DP. It applies to the binary row model with one guard of each dyadic depth 1 through a and at most q mixed guards of odd part q, where q is odd prime. For strict self-dual coverage, omit odd-order guards.

Normalize the order-two guard and put R=2^(a−1). Each sign has Rq guaranteed covered positions. The uncovered half-rows of the two signs are disjoint parity halves. Each pure higher-order guard contributes a single coset on exactly one remaining half, with total per-column sizes R−1. A mixed guard with dyadic order exponent b≥2 contributes 2^(a−b) cells on exactly one of the two remaining halves in its column. A mixed guard with b=0 contributes R on the minus side only. A mixed guard with b=1 either contributes a full column on both halves or is redundant. Let c count the b=1 guards, and let M count total available mass of the other mixed guards on the two half-sheets.

**Exact maximum combined coverage**
```
2Rq + q(R−1) + c(R+1) + M.
```

Proof: if the effective order-2q guards use t distinct columns, those columns contribute 2Rt and replace all pure higher-order contributions within them. On the other q−t columns, the pure higher-order guards cover at most (q−t)(R−1) cells. Adding other mixed mass M gives the formula as an upper bound since t≤c. To attain it, put every pure higher-order guard on the plus-side half and make their cosets disjoint, leaving one row; assign every mixed guard a distinct column. Use both halves for order-2q guards and put all other mixed guards on the minus half. This attains every term of the bound. No assumption about uniqueness of the complete one-sign cover enters.

| Period | Best total holes, odd orders allowed on one sign | Best total holes, even orders only |
|---:|---:|---:|
| 24 | 8 | 12 |
| 80 | 21 | 29 |
| 112 | 34 | 42 |

In any maximizing placement, every order-2q guard must be effective in its own distinct column; all pure footprints are disjoint on the remaining columns (provided at least one remains); no other mixed footprint may overlap either the base contribution or another such footprint. These are equality conditions for the sum objective, not a classification of every Pareto point. Deleting the odd-order guard in the strict variant costs exactly R per such guard. This simple mass proof is complementary to the [exact full-minus slice](./euler-critical-riesel-full-minus-opposite-sheet.md), where the maximizing placement is constrained.
