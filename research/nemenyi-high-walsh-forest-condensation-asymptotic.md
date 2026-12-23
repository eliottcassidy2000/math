# Stable high-Walsh forest species has a giant coherent tree

Extend Erdős's separate forest-only endpoint census and the [signed Otter tree growth law](nemenyi-even-edge-tree-otter-cancellation-asymptotic.md). The high endpoint forest contributions to A000568 have an exact exponential growth and a condensation property: a single sign-compatible tree carries essentially all the positive spectral defect, with a tight Boltzmann fringe.

Remove all matching edges (they pad at zero defect). Let δ=2e−v on the remaining forest, counting one optional isolate at defect−1. Let u_m be the connected sign-compatible tree counts. With no nonmatching trees of sizes3 or4, put
[
T(z)=\frac{U(z)-z-z^2}{z^2}.
]
A nonmatching connected tree on m vertices has cost m−2; even trees repeat freely, odd trees at most once. The stable defect generating function is
[
P(z)=(1+z^{-1})P_0(z),\qquad
P_0(z)=\exp\left(T(z)+
\sum_{k\ge3,\ k\ odd}T(z^k)/k+
\sum_{k\ge2,\ k\ even}T(-z^k)/k\right).
]
The optional isolate and component parity rules are exactly those of the high Walsh endpoint. For fixed δ this counts padded forest supports once n is sufficiently large of the required parity.

Let ρ,c be the rooted constants of the signed Otter theorem: ρ≈.38614749, c≈1.36986257. T has the same unique dominant singularity ρ and nonanalytic term (c³/(3ρ²))(1−z/ρ)^(3/2). All other terms inside log P_0 analytic at ρ. Hence
[
f_\delta=[z^\delta]P(z)
\sim K\rho^{-\delta}\delta^{-5/2},
\qquad K=\frac{P(\rho)c^3}{4\sqrt\pi\rho^2}.
]
This follows directly from exponentiating the local Puiseux expansion and the same singularity transfer. Numerical evaluations (not exact rational constants): P(ρ)≈4.36868587, K≈10.62283537, ρ^−2≈6.70646350. For even n the stable top-minus-s forest count is f_{2s}; for odd n it is f_{2s−1}. Thus both have exponential base 6.70646... per s, with asymptotic ratio odd/even exactly ρ. This is only the forest sector, not a bound on all cyclic graph supports.

## One giant coherent tree

Choose uniformly among the finitely many forests of defect δ, omitting matching padding. Fix any finite remainder F after removal of the largest component and write w for its defect (possibly −1 for an isolate). For δ large, every choice of one connected coherent tree with δ−w+2 vertices extends F to such a forest; the added tree is larger than all components in F, so the odd nonrepetition condition causes no additional restriction. Conversely a forest with that specified remainder must arise this way. Its count is u_{δ−w+2}. The ratio to f_δ tends to
[
\frac{\rho^w}{P(\rho)}.
]
Summing over the countable finite remainder types gives one, since P(ρ) is precisely their normalizing series. Therefore the remainder distribution converges in total variation to this explicit law (pointwise convergence of probabilities to a probability distribution on a countable set implies total variation convergence). In particular the largest coherent tree is unique with probability tending to one, and the residual total defect is tight. One physical tree, not a diffuse gas of moderate trees, carries the growing forest spectral defect.

The limiting fringe is a product of independent component presences/multiplicities: even-size tree types have geometric laws with parameter ρ^(m−2), odd types Bernoulli with odds ρ^(m−2), and the isolate is Bernoulli with odds ρ^−1. This follows by factorization of P and explains the positive finite normalizer. The expected residual defect is finite because T'(ρ) is finite (tail m^−3/2). No claim is made about the largest component in the *full*, cyclic-support spectrum.

Archive roots: [n7 giant component / diameter refutation](https://github.com/eliottcassidy2000/math/commit/740d786f434de134c2b84859e4c7595a5a412b7e), [reverse forest and boundary disk](https://github.com/eliottcassidy2000/math/commit/10fdf80636e50640198b16cfdec3703b81114b97), [five clocks of logarithmic structural time](https://github.com/eliottcassidy2000/math/commit/6ae8ea836d6353b56c7d948d74bb41c03f992f71). This is an exact asymptotic component law within the marked tournament Walsh domain.
