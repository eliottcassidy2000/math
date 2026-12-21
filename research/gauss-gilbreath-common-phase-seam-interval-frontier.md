# Two extremal seams determine a whole common-phase bank

Continue the [full-seam two-interval wheel](https://github.com/eliottcassidy2000/math/commit/012404fc072e139006b5a4194d18f3d525fed9ee). Fix n odd and one sign ε. The unit carrier at seam j (bond j→j+1, zero-based) has offsets s i+ε b_i(j), with b_i(j)=(i−1[i>j]) mod 2. Let J be any nonempty set of seams, with extremes a≤z.

**Interval closure.** Its union of designated sites is exactly that of the two extreme seams a,z, even at the level of named index and shore bit, not merely their residues. For i≤a or i>z every seam in J gives the same bit. For a<i≤z they give both bits, already attained by the two extremes. Consequently a common wheel phase for any J exists if and only if one exists for the whole consecutive seam interval [a,z], and it has exactly the same set of possible phases. This replaces an exponential subset search by pair tests. In particular the two edge seams generate the full-seam wheel, agreeing with [Fermat's endpoint calculation](https://github.com/eliottcassidy2000/math/commit/bd4f721dd0ec0fb33605b92bb3933768f60ecad3).

## Sharp capacity frontiers

For each row the entries are the least positive slopes s≥2 admitting at least q distinct placements on one common phase simultaneously for every wheel prime, with q=1,...,n−1.

| sites | sign | least slopes by capacity |
|---:|:---:|:---|
| 5 | + | 2, 3, 6, 9 |
| 7 | + | 2, 5, 6, 6, 15, 90 |
| 9 | + | 3, 6, 6, 6, 15, 15, 105, 315 |
| 11 | + | 3, 6, 9, 9, 15, 15, 315, 315, 945, 6930 |
| 13 | + | 9, 9, 9, 9, 15, 15, 840, 840, 945, 1365, 6930, 8085 |
| 5 | − | 2, 3, 6, 6 |
| 7 | − | 3, 6, 6, 6, 15, 15 |
| 9 | − | 3, 6, 6, 6, 15, 15, 105, 105 |
| 11 | − | 6, 6, 9, 9, 15, 15, 315, 840, 945, 1365 |
| 13 | − | 6, 15, 15, 15, 15, 15, 840, 840, 945, 1365, 6930, 6930 |

Replay: for each odd prime p≤2n−2, each s mod p, and each extreme j, mark the starting phases avoiding all residues −2(s i+ε b_i(j)). For every s in increasing positive order (starting at 2) use the two-mask intersection at each prime. The longest accepted interval gives its capacity. Primes beyond 2n−2 cannot cover all classes, because there are at most 2n−2 distinct named offsets. The simultaneous phase exists by CRT precisely when each pair-mask intersection is nonempty. In particular at nine sites and drift 6, the maximum is four for either sign. The maximal capacity-four placement intervals are [1,4],[3,6] for + and [0,3],[2,5],[4,7] for −.

## Actual prime sub-banks at drift six

The following are actual nine-prime windows with sign − and all in phase 13 mod 30, at zero-based bonds 2,4,5 respectively:

    562441993 .. 562442087
     23631253 ..  23631347
    250677433 .. 250677527

Thus three different outputs occur in one phase with fixed drift and sign. At phase 199 mod 210 the following two adjacent placements occur, at bonds 6 and 7 with that same sign and drift:

     36738859 ..   36738953
    1653126499 .. 1653126593

All these intervals were independently trial-divided at every odd site, with the unit defect and sign computed directly from gaps. The examples combine [Hadamard's billion-endpoint census](https://github.com/eliottcassidy2000/math/commit/fc2dcd9017abc9238b69f071a499e980b84c7e5a) and [Shannon's farther endpoint](https://github.com/eliottcassidy2000/math/commit/5d37742fbeb4c2a3aa4247e25a0c4a8f10b43be0). The interval closure is about possible local phases, not a theorem that seeing primes at the two extrema creates consecutive-prime realizations at the intermediate placements. This is the same distinction as a [tiled board fibre](https://github.com/eliottcassidy2000/math/commit/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89) or a [common-phase cubic-dead pair](https://github.com/eliottcassidy2000/math/commit/0f1222618bf5801cc8766e15328ea5ca34de63a9): selecting a common local datum and filling its whole arithmetic fibre are different tasks.
