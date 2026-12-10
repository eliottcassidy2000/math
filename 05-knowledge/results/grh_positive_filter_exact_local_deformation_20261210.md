# A near-harmonic cluster has an exact, unique locally deformed positive filter

This extends [Gauss's harmonic-cluster optimum](https://github.com/eliottcassidy2000/math/commit/ce394e69cd25fdfadd678d0058fb7bae8cf73a9e) from approximate cancellation by a geometric packet to **exact cancellation at arbitrary nearby ordinates**. This is an unconditional local Fourier optimization. It does not assert that GRH zeros form such clusters, or that the resulting filter has all its Mellin zeros on the critical line. In particular it is not an unconditional prime-sign certificate.

Scale the central frequency to 1. For each m there is an open neighborhood of ω=(1,2,…,m) with the following property. For every real frequency vector in that neighborhood the shortest interval supporting a probability measure annihilating all ω_j has a unique minimizer up to translation. It is an (m+1)-point positive packet, symmetric after centering, and its endpoint, node positions and weights are real-analytic in ω. At the harmonic vector they are the equally spaced packet on [−mπ/(m+1),mπ/(m+1)].

## Construct the packet by an invertible Hermite system

Represent a centered symmetric measure by each nonnegative node and the combined mass of its orbit under t→−t. The zero node is kept fixed when the number of nodes is odd; all positive nodes, including the endpoint a, may move. Impose normalization and the m cosine moments. The number of parameters equals the m+1 equations.

At the harmonic solution a row functional annihilating the Jacobian corresponds to a polynomial P(cos t) of degree at most m. Variation of each orbit mass makes P vanish at every representative; variation of each positive node makes the derivative vanish there because the orbit mass is positive. Every positive t_i is strictly between 0 and π, so its root in cos t is double. If zero is also a node, it gives another root at cos t=1. Counting multiplicity gives m+1 roots, forcing P=0. This proves invertibility and the real analytic implicit-function theorem gives the perturbed packet, with weights still positive and nodes still distinct.

## Certify optimality without assuming symmetry of competing measures

Seek an even test function S(t)=Σ_(j=1)^m d_j cos(ω_j t) with no constant, vanishing at every representative and with zero derivative at every positive interior representative. There are m homogeneous equations, but the weighted sum of its value equations vanishes identically by the constructed moments. At the harmonic vector the rank is m−1: viewed as a polynomial in cos t, the specified roots and multiplicities total m, so the kernel has dimension at most one, and the harmonic dual certificate gives the nonzero solution. A nonzero minor persists. Normalize a coefficient of that harmonic vector to choose a real-analytic continuation of S.

At the harmonic vector S is strictly positive on the interior except at its prescribed double zeros, and has simple endpoint zeros. This follows also from the root count of the harmonic certificate (cos t−cos a)|Q(t)|². These signs persist under small perturbation: positive second derivatives at the stationary roots, inward derivative at the endpoint, and strict positivity on the remaining compact subintervals. If zero is a node, evenness gives its stationary derivative and its second derivative stays positive as well. Thus S is nonnegative on the new interval and vanishes only at the packet nodes.

A competing measure of no larger span can be translated into that centered interval; translation does not change the zero-moment requirements. It integrates S to zero, so it must be supported on these same nodes. Its weights are unique: the square complex matrix of normalization and frequencies 1 through m at the harmonic vector is Vandermonde, and its determinant remains nonzero nearby. Therefore the competing measure must use both endpoints and the same positive weights. This proves the sharp span and global uniqueness for each nearby frequency vector.

## A differential of the minimum span

Write the nodes with their original individual weights w_i and S'(a) for the endpoint derivative at the harmonic solution. Differentiating the zero moments and forming the harmonic dual linear combination cancels all the weight terms and all the interior node motions. The remaining equation is
`2 w_end S'(a) da = Σ_j d_j dω_j Σ_i w_i t_i sin(j t_i).`
This gives the first derivative of the minimal window 2a in any perturbation direction, without computing the whole perturbed quadrature. Under uniform frequency scaling, it gives da=−a times the relative change, as it must. The admissibility of this optimal packet for any additional restriction on Mellin zeros is a separate question; the exact geometric packet still provides the known safe approximate alternative.
