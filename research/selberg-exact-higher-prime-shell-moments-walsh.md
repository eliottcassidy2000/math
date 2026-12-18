# Exact higher prime-shell moments from one marked interpolation

This extends [the prime-window Gram construction](https://github.com/eliottcassidy2000/math/blob/3f239bae7e590e2a482fcfb1288690f9e599b548/research/selberg-prime-window-gram-control.md) from pairs to all prescribed finite polynomial tests without constant or linear terms. It is conditional on the marked interpolation and Lipschitz repair in Qiyuan (Alex) Gu's seminar attachment (Proposition 4.2 and its proof), with a common setup for finitely many interpolants. It is not a verification of that manuscript, an automorphic construction, or a claim about first moments. The related [real-degree paper](https://hexagonmath.org/2612.03803v1) uses a different interpolation scheme.

Let q_1,...,q_s be linearly independent real polynomials in r variables, each vanishing to order at least two at zero. Write w_p=(log p)^40/p and z_p=(a_1(p),...,a_r(p))/(log p)^20. Under the interpolation premise, there is a fixed center M in R^s and epsilon>0 such that every bounded schedule of vectors T_j with ||T_j-M||≤epsilon is realized *exactly*, for all sufficiently large j, by a fixed family of r interpolants:
   
    T_{j,l} = sum_{2^j≤p<2^(j+1)} w_p q_l(z_p).

The same family works across the entire prescribed schedule. We may take the marked coefficient cutoff arbitrarily far out. Realization of moments here means these explicit weighted prime sums, not moments of values of the L-functions.

## Selection of the finite register

In the Gu premise the selected primes in shell j have total weight converging to W>0, and prescribed normalized coordinates may take any values in [-1,1]. Choose a fixed finite grid of nodes v_h within (-1/2,1/2)^r such that for a polynomial in the span of the q_l, all its partial derivatives vanishing at every node implies that polynomial is zero. A Cartesian grid with D points on each axis suffices when D is the largest total degree: each derivative has degree at most D-1 in each axis, and multivariate interpolation makes it zero; the remaining constant term vanishes by hypothesis.

Color selected primes cyclically among the N nodes. The weight w_{j,h} of each color tends to W/N: the counting discrepancy is at most one per color and summation by parts gives weight discrepancy O(j^40 2^(-j)). The marked moment map for a shell, as the nodes move independently, is

    Phi_j((u_h)_h) = sum_h w_{j,h} (q_1(u_h),...,q_s(u_h)).

At the fixed base (v_h), the limiting Jacobian is onto. Indeed a linear relation on its rows would give a linear combination of the q_l with all partial derivatives zero at all nodes. Fix any right inverse R of this limiting Jacobian. On the s-dimensional slice (v_h)+R t, the limiting derivative at t=0 is the identity. For j sufficiently large the derivative stays within 1/4 of the identity on a uniform small ball. The inverse contraction t -> t+y-Phi_j(v+Rt) gives inverses for every shell on one fixed closed ball about M=lim_j Phi_j(v), with a uniform Lipschitz bound. Use an even smaller concentric ball for targets T_j so that there is positive room for repair.

## Repair the whole bank at once

Gu's interpolation premise says the repair coefficients are O((log p)^(-3)), with a uniform Lipschitz bound in sup norm for the marked normalized inputs, in this same weighted norm. Thus on repair primes in shell j, z_p=O(j^(-23)), including differences in proportion to the marked-input difference. Since q_l vanishes quadratically, q_l(z_p)=O(j^(-46)) and its Lipschitz cost in marked inputs is O(j^(-46)). Summing with w_p uses sum_{shell} 1/p=O(1) and gives uniform O(j^(-6)) bounds both for the repair moments and their Lipschitz constants. If a test starts in degree k, the corresponding bound is O(j^(40-23k)). At unselected, unrepaired primes z_p=0, which contributes zero.

Let y_j be the *marked* moment vector in shell j, and use the local inverse above to prescribe the marked prime values. Let U_j(y) denote the moment produced by the actual repair, allowing dependence on every y_i. Put y -> (T_j-U_j(y))_j on the product of the uniform balls with sup metric. Starting late enough makes it a self-map and strict contraction. At its fixed point, all shell moments are exact. The argument does not presume the repair is local to a shell. Linear tests are excluded: their repair bound in this weighting would be O(j^17), not small.

## Explicit Boolean/tournament chart

For diagonal second moments and squarefree monomials of degree >=2, the fixed nodes can be just the 2^r sign vectors c*s for 0<c<1/2. The derivative with respect to coordinate i of a linear combination P at a node is

    2 d_i c s_i + sum_{I containing i, |I|>=2} b_I c^(|I|-1) product_{k in I minus i} s_k.

These are distinct Walsh characters for each i. Their orthogonality proves the rank with no grid and no cubic term mixed into a pair read. The center has diagonal W c² and every squarefree cross moment zero. In particular with three channels one can pin all six Gram entries and prescribe an arbitrary sufficiently small signed third-moment schedule, including alternating signs with exactly unchanged Gram data.

This gives a direct archive transfer: the three free reference-triangle bits of the K4 XOR chart become the three sign axes, and the fourth face is the product of the first three in sign notation. The eight charts share the same lower-order blind spot as the parity tetrahedra in the [Ferrers sign cube](https://github.com/eliottcassidy2000/math/commit/eb9695ce7a61099dfc1a9e7c055d1b3cf7fced). Here the Walsh derivative is what makes that hidden register independently adjustable *after* the global analytic repair. Neither a PSD Gram test nor an all-pairs tournament read can see this prescribed third channel. This statement does not transfer it to the actual primes' unweighted arithmetic statistics, Pollock height windows, or GRH.
