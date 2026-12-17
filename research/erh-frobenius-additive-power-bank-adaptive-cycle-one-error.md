# Adaptive fault localization on the alternating power-bank cycle

The [bipartite additive divisor bank](https://github.com/eliottcassidy2000/math/blob/3ddf6aafda9fefc56cfe4f2293015ddc2cfef08e/research/erh-frobenius-semidir-power-bank-exact-rank-and-fault-distance.md) is a difference-potential observation on K_(m,m) in the balanced case. With at most one arbitrary wrong report and **no physical rereads**, first query one Hamilton cycle of N=2m edges, then choose chords adaptively. For m≥3, the exact worst-case count **among strategies with this fixed first stage** is
```
N + 1 + ceil(log₂(least odd integer ≥ m)).
```
For example m=5 uses 14 reports instead of 15 fixed, and m=6 uses 16 instead of 18 fixed. For m=4 it still uses 12. This does not claim the globally optimal adaptive strategy must start with a cycle.

## One cycle becomes an interval search

Orient the cycle and sign its reports along traversal. Their sum is zero iff all first-stage reports are correct: a single wrong value has nonzero signed error. In the zero case recover all potentials up to overall translation and stop. Otherwise the cycle sum s is nonzero, the fault is already spent, and **every** cycle edge is still a possible faulty slot. For an assumed faulty edge, subtract s from its traversal-signed report; this gives one consistent set of potentials. These N candidate ledgers are distinct.

A chord, oriented from one endpoint to the other, has two predictions: take the reported sum along that oriented cycle arc and subtract s if the assumed error lies on it, or do not subtract s otherwise. Since chord endpoints lie on opposite shores, a chord divides the N positions into two odd-length circular intervals. An unused chord must have both lengths at least three. This is a read on one common interval of possible bad slots, not a majority vote across independently corrupted measurements.

The first chord can therefore do no better than make its larger answer class the least odd integer at least m. Such a chord exists. After that first answer, the candidate slots form one contiguous interval of size k≤N−3. In that interval one can implement an ordinary median split: take a prefix of length l=⌊k/2⌋ and extend it backwards outside the candidate interval by zero, one or two edges so that its total length is odd and at least three. At least three edges are outside the candidate interval, so the extension meets no other candidate. The resulting length is at most N−3 (also for N=6), hence it is an available chord. It cannot have been queried before, because it gives both predictions among the current candidates. Continue with the surviving contiguous interval; a median search takes at most ceil(log₂ k) more reads. This proves the upper bound.

For the lower bound, choose any nonzero first-stage syndrome. Each of the N possible faulty slots gives a feasible ledger. Every unused chord has just the two interval answers above, so an adversary chooses the larger odd part of the first chord and then the remaining binary decision tree needs depth at least the ceiling of the log of its size. This matches the strategy.

There are two exact parallels with the guard work: preserving the report palette is separate from recognizing a connected cycle, and a marked circular arc preserves which side of the one faulty position a read crosses. The graph code here is a finite power-mean model, not a statement about analytic zeros or prime occurrences.