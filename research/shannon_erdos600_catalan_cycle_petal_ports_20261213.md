# Catalan chart loss at a shared cycle port

Use the marked #600 model: vertices carry labels in Z/p for odd p, mass is their sum W, and an edge with label r_u+r_v pays a common nonnegative subadditive loss ℓ, with ℓ(0)=0. This extends the [bipartite cactus and odd unicycle calculation](https://github.com/eliottcassidy2000/math/commit/9b864f1abaeb141ba9eca54e0c74d9d65cb2f95a) to bouquets with arbitrarily many odd and even cycles at one port. It prices actual losses in the marked model once the local table is given; it is not either unrestricted limit in Erdős #600.

## A cycle as a two-label port kernel

Fix the common port phase r and let t be the mass of the other vertices of the cycle. The exact kernels are
```
even: E_r(t)=2 ℓ(t+r);
odd:  O_r(t)=ℓ(t)+ℓ(t+2r).
```
Put the chart labels in their alternating edge classes while walking around the cycle from the port. For even length both classes cover every vertex once, so both sums are t+r. For odd length one class misses the port and the other counts it twice, so the sums are t and t+2r. This proves the lower bounds by subadditivity. Conversely prescribe these two class sums, put each sum on one chart in its class, and set other labels zero. Starting with r, recover the vertex phases successively from the edge sums. The alternating closing condition is exactly the stated class-sum condition; those recovered vertex phases then have the required mass. Thus the lower bounds are attained at every r,t. Cycle lengths do not enter the price once their parity is known.

For e even and o odd petals, denote cyclic min-plus convolution by *. The exact loss is
```
min_r [ E_r^{*e} * O_r^{*o} ](W−r),
```
where power zero is the delta kernel. Every E_r^{*e}(t) for e≥1 is simply 2ℓ(t+e r), by subadditivity with one petal carrying all the nonzero shifted mass. One can binary-power O in O(p^3 log(o+1)) time across every r. This uses no treewidth search through the interiors. Petal lengths ≥4 for even and ≥5 for odd give triangle-free physical shores whenever the marked chart realization applies.

## Exact examples and a shared-port obstruction

* All even petals: the answer is 2 min_r ℓ(W+(e−1)r). If the only zero of ℓ is at 0, this vanishes exactly when gcd(p,e−1) divides W. The shared port therefore allows zero loss for every W when there are two even petals, although a single even petal costs 2ℓ(W).
* One even and one odd petal: the exact loss is ℓ(W), for every such table. If a is the full even mass and b the odd mass excluding the port, then a+b=W; the price is 2ℓ(a)+ℓ(b)+ℓ(b+2r)≥ℓ(W). Take a=0, b=W, r=−W/2 to attain equality.
* This last equality extends from a single even cycle to **any bipartite core with a perfect matching**, joined to one odd cycle at one port. Every matching in the core sees the full core mass a, providing the same lower bound. For the upper bound give the bipartite core alternating phases r,−r. Its two shores are balanced, so it has mass zero and every core edge is tight. Choose the same odd-petal kernel as before.
* With at least one odd petal and the only zero of ℓ at 0, zero loss forces r=0 by the odd-cycle return, so it forces W=0. Moreover if δ is the least positive value of ℓ, every nonzero r charges at least oδ: each odd petal has one of t,t+2r nonzero. At r=0 the exact loss is 2ℓ(W) by subadditivity, routing all the mass into any one petal. Thus for oδ≥2ℓ(W) the exact optimum is 2ℓ(W), regardless of the number of even petals. This records the cost of forcing several odd returns to share one phase.

A replay on the figure-eight with an even four-cycle and odd five-cycle verifies the formula at small composite and prime moduli, and illustrates how the proof distinguishes fixed port phase (two charges) from the optimized total (one charge). No claim that a synthetic subadditive table is itself a realized Catalan chart is needed for the formulas.
