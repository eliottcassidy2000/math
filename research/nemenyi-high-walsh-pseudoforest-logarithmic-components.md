# High-Walsh pseudoforests: logarithmic cycle count and Beta(1,1/4) size-biased component

The [coherent unicyclic index](nemenyi-coherent-unicyclic-walsh-dihedral-cycle-index.md) implies a different asymptotic component regime from [forest condensation](nemenyi-high-walsh-forest-condensation-asymptotic.md). Restrict to pseudoforests (every component a tree or unicyclic); discard matching padding and record defect δ=2e−v, with optional isolate. The stable counts grow as Cρ^−δ δ^−3/4, and the number of unicyclic components has mean and variance (1/4)logδ+O(1). There is no single giant carrying asymptotically all defect in this regime.

Let P_tree(z) be the forest stable product, including isolate; let L(z)=Σ_l L_l(z) count connected coherent unicyclic graphs by number of vertices, which is also their defect. The same even-repeat/odd-distinct rule gives the pseudoforest product with unicyclic count marked by u:
[
P(z,u)=P_{tree}(z)\exp\left(
u L(z)+\sum_{k\ge3,\ k\ odd}\frac{u^k L(z^k)}k+
\sum_{k\ge2,\ k\ even}\frac{u^k L(-z^k)}k
\right).
]
Note the vertex/cost parity for unicyclic types agrees exactly. By the preceding index L(z)=−¼log(1−z/ρ)+L_0+O(√(1−z/ρ)), with convergent Puiseux remainder. The terms k≥2 are analytic near ρ uniformly for u in a complex neighborhood of 1; P_tree(ρ) is positive finite and has only a higher-order singularity. Hence
[
[z^\delta]P(z,u)\sim
\frac{K(u)}{\Gamma(u/4)}\rho^{-\delta}\delta^{u/4-1},
]
uniformly for u near1, where K(u)=P_tree(ρ) exp(u L_0+Σ_{k≥2}u^k L((−1)^{k-1}ρ^k)/k). Standard uniform singularity transfer applies by the same unique dominant singularity established for R. In particular at u=1 the polynomial decay is δ^−3/4, compared to δ^−5/2 for forests.

Dividing the marked series coefficient by its value at u=1 gives the probability generating function of the count C_δ of unicyclic components in a uniform stable pseudoforest. Taking logs gives (u−1) log δ/4 plus an analytic bounded term near u=1. Differentiation yields mean and variance log δ/4+O(1). Substituting u=exp(it/√(logδ/4)) in the centered characteristic function proves convergence to a standard Gaussian.

## Tree fringe remains tight

For any fixed forest component configuration F of defect w (including optional isolate, matching padding omitted), its probability is the pure unicyclic coefficient at δ−w divided by the combined coefficient at δ. The asymptotic ratio is ρ^w/P_tree(ρ). The limiting probabilities over all finite forests sum to one by that generating function, so the forest fringe converges in total variation to the same Boltzmann fringe as in the pure forest condensation result. In particular its defect is O_P(1), and the total unicyclic mass is δ−O_P(1).

## Size-biased split law

Mark a single unicyclic component by its size l. Let l_c=[z^l]L, so l_c~ρ^−l/(4l). The expected number of size-l components at total defect δ is
[
\frac{l_c}{[z^\delta]P(z,1)}[z^\delta]\frac{z^l}{1-(-1)^l z^l}P(z,1).
]
For l/δ→x strictly between0 and1 the higher powers of z^l are exponentially smaller, and this expectation is asymptotic to (1−x)^(-3/4)/(4l), uniformly on compact subintervals of (0,1).

Choose a uniform unit of positive defect in the pseudoforest (the isolate correction is at most one), and report the normalized size l/δ of its containing unicyclic component. The tight tree fringe makes the probability of selecting a tree vanish. Multiplying the preceding count by l/δ and summing over l in a macroscopic interval gives the density
[
f(x)=\frac14(1-x)^{-3/4},\quad 0<x<1.
]
Its integral is one, so there is no hidden endpoint mass and the normalized size converges to Beta(1,1/4). In particular the mean size-biased component fraction tends to 4/5 and the largest cannot tend to one in probability (if it did, the size-biased fraction would too). This beta law is specific to the unicyclic logarithmic layer, not an assertion of a full Poisson–Dirichlet partition for all connected supports.

Three archive roots: [Poisson–Dirichlet cut loss](https://github.com/eliottcassidy2000/math/commit/40f62f34930c7fe4adc5ca9c770946df15efbde8), [Gaussian/Poisson–Dirichlet rare Pollock gcd marks](https://github.com/eliottcassidy2000/math/commit/675a33ff6e9a4b216f91ec5093b2a00a6cd1309b), [A000568 Gaussian cycle average](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c). The phase change from tree condensation to logarithmic cyclic partitions is exact in the truncated graph species; graphs with two or more independent cycles are not included.
