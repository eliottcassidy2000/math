# Two matching limits of the growing Kummer window

For [the growing transition theorem](https://github.com/eliottcassidy2000/math/commit/266232451ec664f0473b1c181339506a095759d0), write its unnormalized density h_b(y)=exp(−2by−3y²/4), y≥0. Completing the square gives

    I(b) = sqrt(π/3) exp(4b²/3) erfc(2b/sqrt(3)).

On b→+∞, the substitution s=b y gives I(b)=(1+O(b^(−2)))/(2b). The normalized transformed kernel tends to 2 exp(−2s) on s≥0, so the physical thickness in log q drops from sqrt(log z) to sqrt(log z)/b. The entropy bracket becomes (1/2)log log z−log(2b)+o(1). This agrees with the broad-interface entropy evaluated at m=2β=1+2b/sqrt(log z): m log((π/m)/sin(π/m))= (1/2)log log z−log(2b)+o(1) in the overlap. The corresponding broad profile Θ/(Θ+x^m) has its weighted mass far on the x>1 side; using (m−1)log x=2b y gives the same rate-one exponential as rescaling the new rate-two law by two.

On b→−∞, recenter at y=−4b/3 and obtain a full Gaussian of variance 2/3, with the lower truncation receding. The entropy bracket is

    (1/2)log log z +(4/3)b² +(1/2)log(4π/3)+o(1).

The quadratic term agrees with the near-critical subcritical saddle. Indeed write ε=β−1/2<0. At the nominal tilt t₀=2e^β the exponent near j=1 is 1−2ε(j−1)−(3/4)(j−1)² plus cubic-order terms. Its maximum is at j=1−4ε/3+O(ε²) and rises by (4/3)ε²+O(|ε|³). To restore maximum one, the true subcritical saddle therefore drops by e^β(4/3)ε²+O(|ε|³); equivalently e^(−β)t_c=2−(4/3)ε²+O(|ε|³). The resulting shift in the leading hard cost is +(4/3)b² z/log z, and the address shift is −4b/3 in y coordinates. The full Gaussian constant is exactly twice the half-Gaussian one inside the logarithm. These matches concern different overlapping asymptotic descriptions of actual failure budgets; they do not require treating the prime marks as independent before the arithmetic moment comparison.
