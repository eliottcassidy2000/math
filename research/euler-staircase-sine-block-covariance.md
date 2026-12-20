# The fair staircase has a logarithmic covariance across a shared boundary

The [fair cross-sheet sine estimate](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) gives a variance cancellation inside a bulk interval. It also separates two distinct relations between bulk blocks. All blocks below are in a fixed compact fraction of the interior of the length board, and use the uniform shortest path at fair binomial time.

First, if the block size l tends to infinity with l log(l)/m→0, the additive constant in its count variance is
```
Var(N_l) = [log l + gamma + log 2 + 1]/pi² + o(1).
```
Indeed the odd reciprocal sum below l is (log l + gamma + log 2)/2+o(1) by subtracting even terms from the harmonic sum. Also l times the odd reciprocal-square tail from l onward tends to 1/2. Substitute both into the linked variance formula; the finite-board error is O(l log(2l)/m).

For adjacent blocks of sizes a,b→∞ with (a+b)log(a+b)/m→0, their count covariance is therefore
```
Cov(N_a,N_b) = −[log(ab/(a+b)) + gamma + log 2 + 1]/(2pi²) + o(1).
```
This follows by subtracting both block variances from the variance of their union and dividing by two. In particular two adjacent equal blocks have limiting correlation −1/2, even though each individual block has Gaussian count fluctuations.

By contrast, separate the blocks by g unobserved lengths and take a/s→A>0, b/s→B>0, g/s→G>0 with s→∞ and s=o(m). Then the count covariance tends to
```
−1/(2pi²) log((G+A)(G+B)/(G(G+A+B))).
```
The linked cross-sheet kernel estimate makes the finite-board error o(1), since all pair distances are of order s and their relative kernel errors are O(s/m). Only odd pair separations contribute; the two alternating parity grids each give the same Riemann integral and together have half the density. The integral of (G+x+y)^(-2) over [0,A]×[0,B] is the displayed logarithm. The one-site choice of gap convention does not affect the limit.

Thus touching blocks share an order-logarithmic fluctuation, whereas blocks separated by a comparable gap share only bounded covariance. This is a covariance distinction for the marked staircase experiment, not a claim of independence of disjoint blocks or of prime adjacency.