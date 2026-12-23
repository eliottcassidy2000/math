# Simultaneously balanced prefixes in batched chain schedules

Cycle 70/223. [Source 000003](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa) mentions parallel lanes and serial streams. This is an independent finite scheduling and integral-rounding theorem, not an implementation technique for any security primitive.

## Theorem
There are r independent chains of lengths l_i≥0 integer, to be placed in T discrete rounds, at most one item of each chain per round, and capacity W per round. Necessary and sufficient conditions are max l_i≤T and Σ l_i≤WT. Moreover one can always achieve simultaneously, for every chain and every prefix t, exactly one of floor(t l_i/T),ceil(t l_i/T) scheduled items, and every round load is either floor(Σ l_i/T) or ceil(Σ l_i/T).
Thus optimum makespan max(max l_i,ceil(Σ l_i/W)) does not require any chain to experience prefix error ≥1. The stronger prefix fairness is compatible with exact batch balance.

## Proof
Necessity is immediate. For sufficiency write a_i=l_i/T, omitting zero chains. Index jobs j=1,...,l_i within chain i. Give this job allowed rounds t if the real intervals [j−1,j] and [(t−1)a_i,t a_i] intersect with positive length. Equivalently
`floor((j−1)/a_i)+1 ≤ t ≤ ceil(j/a_i)`.
Assign a fractional amount equal to this overlap length to the job in that round. Every job obtains total one, each chain-round receives exactly a_i≤1, and each round receives exactly Σa_i≤W.

Construct a finite flow network: source to every job with capacity and lower bound one; job to allowed chain-round nodes with capacity one; each chain-round node to its round node with capacity one; each round to sink with lower bound floor(Σa_i) and upper bound ceil(Σa_i). All bounds integral, the fractional construction is feasible, and the integral flow theorem (subtract lower bounds and reduce to integer-capacity max flow) gives an integral assignment. Since Σa_i≤W integer, no round exceeds W.

For prefix t, any job j≤floor(t a_i) has deadline ceil(j/a_i)≤t, so all such jobs have been scheduled. Any job j>ceil(t a_i) has release floor((j−1)/a_i)+1>t, so none has been scheduled. Counts are therefore between the two prescribed integers. To enforce within-chain order, sort that chain's assigned rounds and assign the j-th round to its j-th job. This keeps the intervals valid: if j<k but their rounds were assigned in reverse order, swapping the two is legal because release and deadline endpoints are nondecreasing in j. Each chain-round had capacity one. The sorted schedule hence satisfies every condition.

The exact minimum horizon follows by taking the least integer T satisfying the necessary inequalities. In the special case Σl_i=WT, every round is exactly full. In a square grid of equal-length chains, this gives literal balanced row prefixes with all columns full, not just a count of available slots. This is a standalone Hall/flow theorem.

Three archive roots: [two-color graceful-tree buffer](https://github.com/eliottcassidy2000/math/commit/ea017a15a1760ce959a565ebef71b8659f9f686d), [progressive chain-based tournament format](https://github.com/eliottcassidy2000/math/commit/6ce661e8549987a235a4466d3f6e7dea62e1f2f), [knight torus seven-site Hall geometry](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31). Peer tensor bond dimension theorem keeps each cut simultaneously optimal; here fractional interval capacities give an actual integer frame with every prefix simultaneously rounded. This does not alter the existing independent research traversal or imply any cryptographic optimization.
