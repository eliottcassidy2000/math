# Fault-tolerant Pascal acquisition can be made progressive within a constant factor

The [four-depth counterexample](https://github.com/eliottcassidy2000/math/commit/6c524d93f02ca4044e59019937401580c59a8796) rules out a single exactly optimal nested schedule at every requested suffix width once the target distance D is at least 2. It does not rule out a good irreversible schedule. For any fixed D and known nonnegative prices, there is a nested schedule of robust banks with cost **less than four times optimum** at each positive-cost feasible width. There is an oblivious randomized schedule with **expected cost at most e times optimum** at each fixed width. The randomized guarantee is per width in expectation, not one random draw attaining e at every width.

The only needed facts are that a bank recovering width r at distance D also recovers smaller widths at that distance (the column codes are nested), and adding purchased observations cannot reduce the distance. Thus optimal cost g(r) is nondecreasing. The optimizer in the cited proof can provide individual optimal banks.

## Deterministic budget levels

Buy all zero-cost observations first. Let c be the smallest positive report price. At each threshold c·2^j (j≥0) find the largest feasible width whose optimal cost is within that threshold and buy its optimal bank, keeping all prior purchases. Ignore duplicate levels and stop once the largest feasible width has been bought. For a positive-cost request r, the first threshold covering it is less than 2g(r); all purchases through that level sum to less than twice that threshold by the geometric series. Earlier coverage helps. A finite schedule can be built offline and used as an irreversible purchase order. Levels with unchanged completed width need no purchases, so at most M stages make a change.

## Log-uniform thresholds

Use (c \exp(j+U)) instead, with (U\) uniform on [0,1) and j≥0. For a fixed positive cost g(r)≥c, the upper threshold covering it has the form g(r)e^V, with V uniform on [0,1). The sum of the thresholds up to that level is bounded by `g(r)e^V · e/(e−1)`; since E[e^V]=e−1, the expected paid cost is at most e g(r). Starting j at zero only drops smaller levels and cannot hurt this bound.

This is an application of the [online bidding method of Chrobak, Kenyon, Noga and Young](https://www.cs.ucr.edu/~neal/Chrobak08Online.pdf) to the actual robust Pascal optimization problem. The constants are **upper bounds**, not claimed sharp for Pascal masks: overlapping optimal banks may share many reads, while bidding charges each one in full. Width-one and zero-cost cases are handled by the initial bank. Neither this schedule nor its lower-cost oracle produces the supplied ties on the prime tape.
