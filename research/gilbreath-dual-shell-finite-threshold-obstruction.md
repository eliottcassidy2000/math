# A finite mixed-character obstruction for marked shells

The [dual-lattice criterion](https://github.com/eliottcassidy2000/math/blob/5f9bf02e26ad8d0cec626c9384713d4daa920360/research/gilbreath-shell-dual-lattice-exact-criterion.md) proves that a bounded dual character obstructs the full simplex/depth law. Here is a quantitative version at one finite shell, with a concrete half-space test rather than only a complex character. Work in the same rescaled coordinates, and compare the empirical measure μ of any nonempty marked shell to the normalized continuous target ν on the simplex times interval. Suppose the latter region contains a Euclidean ball of radius ρ>0, with density 1/vol(D) there, and both measures are supported in a fixed bounded set of diameter R. Let v≠0 be any vector in the dual lattice.

If |v| is very small, multiply it by a positive integer to obtain a dual vector w with 1≤|w|<2; if |v|≥1 take w=v. Then there is a real **threshold on the projected coordinate** w·x whose empirical CDF and target CDF differ by at least
```
c_D / (1+|w|R),
```
with a positive constant depending only on the fixed region and dimension, not on the translating residue class or number of lattice points. Thus a uniformly bounded nonzero dual vector gives an effective obstruction already in the one-dimensional CDF of one mixed linear observable.

Proof. All empirical points satisfy w·x≡θ mod 1 for a single θ, so the empirical projected measure has at most L=2+ceil(|w|R) atoms. Project the inscribed ball. In a central interval of length ρ|w|, its normalized projected mass is a positive fixed constant c_0: rescale the axis back to the ball, where the central slice has fixed positive volume. The target projected law is continuous there since ν is Lebesgue on D. The L empirical atom sites divide that interval into at most L+1 gaps, so one gap carries target mass at least c_0/(L+1). The empirical CDF is constant across its interior, whereas the target CDF changes by that amount. At one of the two limiting endpoints the absolute discrepancy is at least half that change. One can choose a nearby interior threshold to obtain the displayed bound with a smaller constant. No choice of the lattice translate alters the estimate.

This quantitative witness concerns the joint rescaled coordinates, not necessarily either original marginal. It does not claim that the shell count alone fails or yield an estimate on actual consecutive primes.
