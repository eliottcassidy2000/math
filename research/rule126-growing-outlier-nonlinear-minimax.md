# The Rule 126 one-spare plateau controls nonlinear recovery too

The exact local saturation theorems [with an explicit residual-depth buffer](https://github.com/eliottcassidy2000/math/blob/c2745b5fffaa82a6af1437d4ec12ff6de39de39a/research/rule126-outlier-plateau-uniform-finite-depth.md) and [with a general pole cutoff](https://github.com/eliottcassidy2000/math/blob/92319de15d606b12c23afe6e1cb251604e952e20/research/gauss-rule126-exact-finite-depth-spare-plateau.md) leave a nonlinear question when e grows. Consider actual measurements of f(k)=w+d/(k+b), with d in a fixed compact positive interval of nonempty interior and b in a fixed compact interval of nonempty interior. Good readings are within εr^(−k); at most e readings are arbitrary. Require k+b_min≥8 for every legal read. For fixed ε>0 and r in the certified interval, let M=N−2e tend to infinity. Uniformly in e≥1 and in the feasible size of the bank (at least 2e+4), the optimal worst-case error in estimating w for the nonlinear model is

    (1+O(1/M)) ε M² r^(−M) G(0,1,6).

A bank containing a one-spare core and a midpoint of feasible limits attain the upper bound. No bank, including one with every permitted read, improves the leading term. This is a nonlinear minimax statement for the envelope and the abstract unknown-parameter family, not a claim about the actual deterministic errors of the public automaton.

## Upper bound via the exact numerator

Take two feasible laws. Their common good set is obtained by removing at most 2e reads. The exact local optimum for weights at b=b_max guarantees that this set contains a triple with weighted interpolation cost at most r^(2e)H_(M+b_max)(0,1,6). This holds for every e once M exceeds the common buffer. Let P be the quadratic numerator of the difference of the two laws. On the triple,

    |P(k)| ≤ 2ε r^(−k) (k+b₁)(k+b₂) ≤ 2ε r^(−k) (k+b_max)².

Its leading coefficient is the difference of limits w. Lagrange interpolation bounds that difference by twice the claimed radius with H_(M+b_max) in place of M²G. The hull midpoint halves the diameter. This upper bound is nonperturbative; in particular its validity does not assume that the two feasible explanations have first been shown to have nearby poles.

## Lower bound via a controlled pair of genuine laws

Choose interior b₀,d₀ and any w₀. First construct a quadratic P with maximal positive leading coefficient A subject to

    |P(k)| ≤ ε r^(−k)(k+b₀)²

at *every legal integer depth k≤M*, not just the depths of a particular bank. By the three-support dual interpolation argument, its coefficient A is exactly εr^(−M)H_(M+b₀)(0,1,6); the unrestricted cheapest triple is the same finite-depth triple from the explicit-buffer theorem. The three legal inputs M,M−1,M−6 bound the coefficients of P in the coordinate k−M by O(εM²r^(−M)), since those nodes are at fixed distinct offsets. Write x=k+b₀ and rewrite the same polynomial as

    P(k) = A x² + D x − d₀ B.

It follows that A=O(εM²r^(−M)), D=O(εM³r^(−M)), B=O(εM⁴r^(−M)). In particular all the displacements approach zero uniformly independently of e. The symmetric pair (w,d,b)=(w₀,d₀,b₀)±(A,D,B) has exact half-difference

    [f₊(k)−f₋(k)]/2 = [P(k)−A B²]/[x²−B²].

Scale A,D,B together by 1−C B², using the unscaled B on the right, for a sufficiently large constant C. The scaled half-difference now obeys the envelope at every legal depth k≤M. To see this, the relative denominator error is O(B²) uniformly because x≥8. The cubic residual compared with the numerator envelope is also O(B²): A=O(εr^(−M)(M+b₀)²), and the smallest envelope for the numerator over the legal suffix is at M. The latter follows because decreasing k by one multiplies r^(−k)(k+b₀)² by r(1−1/(k+b₀))²>1 as long as both probes are legal. The scaled laws remain interior. They give two limits separated by 2A(1−O(B²)).

For any chosen bank, at most 2e readings lie at depths >M. Split those readings into two groups of size at most e. In one group report the first law and in the other report the second; at every depth ≤M report the average. This one transcript is legal under both laws, so every estimator has error at least A(1−O(B²)) in one interpretation, independently of the number and placement of spare reads. Finally H_(M+b)(0,1,6)=M²G(0,1,6)(1+O(1/M)) uniformly for bounded b. This sandwiches the nonlinear value.

Archive route: [common marked Newton frame](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) for the exact numerator, [private-owner transport](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md) for assigning distinct corruption shores, and [critical discrete tilt](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) for controlling the residual in the same scale before taking a limit. No transfer to Rule 30 or actual primes is inferred.
