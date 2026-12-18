# Five slots for a fixed index sum and cubic total by the K4 Hadamard chart

For any rational cubic f, away from primes dividing its denominator or leading coefficient and for **p>2^20**, every pair of targets (sum n_i, sum f(n_i)) modulo p^a admits a law on five indices with both constraints and with each physical index exactly uniform. The product law works over arbitrary products of these prime powers. Thus any periodic bank with density >4/5 supplies **five distinct admitted indices** for every such simultaneous congruence. This lowers the [six-slot two-mark bound](https://github.com/eliottcassidy2000/math/blob/127f6ba560bc8964f4cb7c0b4c7743ae0bf1b998/research/pollock-uniform-marginal-four-six-eight-slot-crt-couplings.md) using the same exceptional-fiber idea as [three slots for one mark](https://github.com/eliottcassidy2000/math/blob/d317142c6a492f6df33978f151eec2b5e9c52683/research/pollock-three-slot-uniform-crt-isolate-the-exceptional-cubic-fiber.md), but its key count is an exact quadratic-character calculation. It is a finite-precision first-moment result, not a prescribed-positive-height interval theorem.

## 1. Four remaining variables: the hidden tetrahedron

Depress f by translating index coordinates and subtract its linear and constant terms, as the index sum is already prescribed. Now count four remaining indices with prescribed sum s and cube sum t. Write x_i=s/4+y_i and use the three nonconstant columns of the four-vertex XOR/Walsh matrix:
```text
(y_1,y_2,y_3,y_4) = (u+v+w, u−v−w, −u+v−w, −u−v+w).
```
These are coordinates on sum-zero vectors in odd characteristic. Then sum y_i²=4(u²+v²+w²), and sum y_i³=24uvw. The total cube constraint becomes
```text
uvw + lambda (u²+v²+w²) = tau,     lambda=s/8,
```
where tau is the shifted target divided by 24. If lambda=0 and tau≠0 there are exactly (p−1)² triples. If both vanish there are 3p²−3p+1. This last case is the only exceptional mark.

If lambda≠0, solve the quadratic in w. Its discriminant in v for fixed u is
```text
(u²−4lambda²)v² + (4lambda tau−4lambda²u²).
```
For a u at which both coefficients are nonzero, the sum over v of its quadratic character has magnitude 1 (the elementary quadratic Gauss count). At most four values of u have a coefficient zero, at which the absolute bound is p. Hence the number of triples is p²+O(5p), with absolute error ≤5p. For the original five-variable law, fixing one index can leave an exceptional four-variable problem at **at most one** input (it must equal the translated total first moment). Away from that input the normalized unfiltered marginal differs from one by at most 5/p, and the exceptional ratio is at most 3.

Also, any three indices with both their sum and cubic total prescribed give at most 3p solutions: eliminate one using the sum and apply the elementary degree-three zero bound to the bivariate polynomial. It is nonzero because the mixed cubic terms are −3u²v−3uv². We use this to bound the conditional operator uniformly.

## 2. Correct the marginal, but keep one exception at most

Use normalized weights p² on the constraint surface of five independent uniform inputs. Delete tuples with at least two exceptional inputs or fewer than three distinct f′-values. The remaining Jacobian on the other variables stays surjective after *any* one index is pinned. For fixed x, tuples with another prescribed exceptional input leave at most 3p completions and there are four possible positions: the lost ratio is ≤12/p. This upper bound works whether or not x itself is exceptional. For the slope failure, once x is pinned there are at most p choices for an additional slope class; each union of two slope classes contains at most four input values. Thus the lost ratio is ≤4^4/p. Write eta=268/p for the total loss and c(x) for the surviving marginal ratio. It satisfies c≥1−273/p and c≤3, and away from the single exceptional input, |1−c|≤273/p.

As in the three-slot [marginal correction](https://github.com/eliottcassidy2000/math/blob/d317142c6a492f6df33978f151eec2b5e9c52683/research/pollock-three-slot-uniform-crt-isolate-the-exceptional-cubic-fiber.md), weight the good solutions by 1+sum h(x_i). The equation is c+Th=1 with T=c·I+4K. The two-pinned bound from §1 gives the symmetric K kernel ≤3 in the uniform-input coordinates. The unrestricted K acts through convolution with the **threefold** mark distribution of (x,f(x)), sandwiched between pushforward onto and pullback from F_p². The pushforward density operator and its adjoint have norm sqrt(p) (the mark map is injective). The [Weil polynomial bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives ≤2/sqrt(p) on each nontrivial mode of the single mark; cubing the mode and multiplying by p gives
```text
||K−P||₂→₂ ≤ 8/sqrt(p) + eta,
```
where P is the constant projection and removal costs ≤eta by symmetry and the row-sum bound. Thus T has bottom eigenvalue at least 1−32/sqrt(p)−1345/p. Solve Th=1−c. Its L² norm is at most
```text
(273/p+2/sqrt(p))/(1−32/sqrt(p)−1345/p) < 3/sqrt(p)
```
at the stated prime cutoff. Here at most one exceptional input contributes a value of |1−c|≤2. Now |Kh(x)|≤3||h||₂ and h=(1−c−4Kh)/c. This gives h≥−37/sqrt(p) away from the exceptional input, and h≥−2/3−37/sqrt(p) at it. Every retained tuple sees the exception at most once, so its weight factor is ≥1/3−185/sqrt(p)>0. The marginals are consequently uniform exactly, not just up to a Fourier error.

The one-pinned Jacobian argument from the [previous note](https://github.com/eliottcassidy2000/math/blob/127f6ba560bc8964f4cb7c0b4c7743ae0bf1b998/research/pollock-uniform-marginal-four-six-eight-slot-crt-couplings.md) preserves each marginal when lifting to prime powers. Taking products over primes and applying the union bound gives a solution in any bank of density >4/5. Separate common period blocks enforce distinct indices.

Here the four-vertex geometry, the Pollock fixed-first-moment ledger, and the reflected-target idea of [Erdős #361](https://arxiv.org/html/2612.28414v1#S2) meet at one specific algebraic operation: recentering four indices puts every exceptional completion on the product xyz=0. The retained exception, rather than a global absolute estimate that ignores it, is what saves the slot.
