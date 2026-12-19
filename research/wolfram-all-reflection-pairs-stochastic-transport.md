# All elementary Wolfram reflection pairs have one-sided transport

For any elementary binary rule f and its reflection f^rev(l,c,r)=f(r,c,l), apply both to the same finite input x. Assume quiescent zero for finite output, or truncate the shared constant exterior and compare differences. Define h_c=f(0,c,1)−f(1,c,0), an integer in {−1,0,1}. Then the output difference at i is the discrete gradient
```
y_i − y_i^rev = H(x_i,x_(i+1)) − H(x_(i−1),x_i),
H(a,b) = h_0(a+b)+(h_1−h_0)ab.
```
In particular their total populations agree, and the difference in the right-half tally at cut i is exactly −H(x_(i−1),x_i).

The potential only takes values 0,h_0,h_0+h_1. These nonzero values never disagree in sign, since the elementary truth table is binary. Thus **the same member of the reflected pair always has its ones stochastically farther left**, for every finite tape. Its orientation is given by the first nonzero of h_0,h_1. When h_0 is nonzero, every nonempty finite tape strictly distinguishes the two first moments. When h_0=0 and h_1≠0, a tape distinguishes them iff it has an adjacent pair. The first-moment difference is exactly −2 h_0 times the number of one-runs, minus (h_0+h_1) times the number of adjacent one-pairs. Only the 64 reflection-fixed rules have h_0=h_1=0.

Proof: the difference can be nonzero only when l≠r and is then h_c(r−l). Expanding the right-hand gradient proves equality. Telescope on a half line, and sum over cuts to get the first-moment statement. This connects the [moment hierarchy](https://github.com/eliottcassidy2000/math/blob/fdefdc3dd916b9af7793377325d832cd90e613fe/research/fermat-wolfram-moment-current-hierarchy.md) and [actual-impulse seam ledger](https://github.com/eliottcassidy2000/math/blob/e5c7226306234773b0975ea9b2bf2dab961464bc/research/littlewood-rule30-public-impulse-moment-and-seam-ledger.md), but with a reflection-pair observable instead of the run-start reference measure.

## Rule 30: exact cost in every Wasserstein power

Here h_0=0 and h_1=1. For each old one-run [s,e] of length at least two, the reflected output's atom at e moves to s in the original output. The remaining atoms stay put. There are no output ones in the interior of that old run under either update; hence this pairing preserves order and minimizes every convex displacement cost. In particular the unnormalized optimal p-th power transport cost for p≥1 is Σ (e−s)^p, and the right-half gap is exactly one on each cut s<i≤e and zero elsewhere.

On the actual impulse every positive-time row has a marked pair at its moving left edge, so the first moment always detects the reflection if both rules are applied to that same row. This is not a statement about the difference between two independently evolved rows or the fixed Rule 30 stationary center.
