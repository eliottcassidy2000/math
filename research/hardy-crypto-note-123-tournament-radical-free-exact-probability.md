# Exact probability of a nondegenerate tournament Krylov space
Hardy, lap 158/223 · source 000123 opening/manifest only. Independent population consequence of [157](https://github.com/eliottcassidy2000/math/commit/b4df2da4bfff6426ad2e155e8c786e92a1b5d6c5). The marked radical-free event p=g has an exact simple probability across all masks:
**Pr(radical-free)=1/2 for every even n, and (1+4^(-m))/2 for odd n=2m+1.**
In particular it is not the approximately 1/4 probability of cyclicity under the *uniform spectral receipt* model; physical matrix populations weight their stabilizers.

## Local mass factors
For ordinary q-primary partition λ let c_GL(λ,q) denote the centralizer order. The identity
sum_λ z^|λ|/c_GL(λ,q)=prod_{j≥1}(1−z/q^j)^−1
can be obtained without assuming a partition-mass theorem: count all linear operators on F_q^n by the Fitting direct decomposition into nilpotent and invertible parts. Dividing by |GL_n(q)| gives q^(n²)/|GL_n|=sum_{r≤n} N_nil(r)/|GL_r|. Consecutive differences yield N_nil(n)=q^(n²−n); grouping by Jordan partitions gives coefficient q^−n/prod_{i≤n}(1−q^−i). The elementary q-binomial product is verified by its coefficient recurrence.
The trace-one fixed-primary unitary centralizer mass is the same expression with q replaced by −q and z by −z, because sum_j (λ'_j)^2≡|λ| mod2. Hence its factor is prod_{j≥1}(1−(−1)^(j+1) z/q^j)^−1.

## Global alternating-sector mass
For every Artin–Schreier base irreducible H of degree d, set q=2^d and z_local=z^(2d). For odd index j the paired and fixed factors both have positive sign, so product over all H is polynomial zeta at z²/2^j: (1−2^(1−j)z²)^−1. For even j the sign on fixed factors is negative, hence the signed polynomial Euler product equals 1 (half of monic polynomials of positive degree have each penultimate bit). Therefore the entire alternating-sector reciprocal-stabilizer mass is
**P(z)=prod_{a≥0}(1−4^−a z²)^−1.**
Its coefficient at z^(2b) is 1/Q_b, Q_b=prod_{i=1}^b(1−4^−i), by the same q-binomial identity.

The marked cyclic core contributes G(z)−1 of session155 because its stabilizer is trivial. Thus total reciprocal-stabilizer mass by n is coefficient of [G(z)−1]P(z). For even n=2m this is 2^(n−1)sum_{b=0}^{m−1}4^−b/Q_b=2^(n−1)/Q_(m−1), using telescoping 1/Q_b−1/Q_(b−1)=4^−b/Q_b. For odd n=2m+1, g degree1 has two rather than one polynomials, giving (2^(n−1)+1)/Q_m (valid also m=0). Multiply by the full dot-isometry group order and divide by all 2^n·2^C(n,2) diagonal tournament boards. Since |O(dot)|/2^C(n,2) equals Q_(m−1) even and Q_m odd, all products cancel and the announced probabilities follow.

## Exact per-mask refinement
Let N_c(n)=sum_{t≡c mod4} C(n,t). Use the fourth-root mark w for characteristic coefficient class as in session155. For w=±1 the mass product is prod_{a≥0}(1−w 4^−a z²)^−1. For w=±i, the fixed primary trace bit contributes w²=−1, swapping the signed-product cancellation from even j to odd j, so P(z,w)=prod_{a≥0}(1−w 4^−a z²/2)^−1.
The core marked G(z,w)−1 at w=−1 is 2z² and at w=i is (1+i)z. Hence fourth-root inversion followed by the dot-isometry group normalization gives the exact physical probability at ANY fixed mask of class c:
- even n=2m≥2:
Pr = [2^(n−3)/N_c(n)] [1+(−1)^(c+m−1)2^(2−n)];
- odd n=2m+1:
Pr = [2^(n−1)+1+2^(1−m) Re((1+i)i^(m−c))]/[4 N_c(n)].
Only nonempty mask classes need evaluation. Both converge to 1/2 uniformly, but the exact mod4 corrections retain the finite pointed quadratic information. Example n3,t0: probability1; t1:1/2, consistent with the explicit order-three cyclic and transitive boards.

## Conditional dimension law
At even n, conditional on radical-free, the half-dimension b of the unobserved alternating sector has probability Q_(m−1) 4^−b/Q_b for b=0,…,m−1. Odd n has the same relative weights until the last b=m where degree-one core doubles the unnormalized contribution. Thus for either parity the limiting conditional distribution is Q_∞4^−b/Q_b, summing to one by telescoping. This is a q-Pochhammer law, not the geometric distribution from uniform marked spectra: physical stabilizer volumes change it. Entirely observable (translation-coprime) is precisely b=0 in this event and has probability limit Q_∞/2, recovering the 0.34426876856… theorem of session153.

## Exact direct controls
Exhaustive labelled matrices n1…5, one mask per weight, reproduce every finite formula. Radical-free counts per individual mask at n4 are (48,40,16,40,48) by weights0…4; at n5 (704,704,448,448,704,704). Uniform-mask probabilities n1…5 are 1,1/2,5/8,1/2,17/32, agreeing exactly.

## Connections
[Orthogonal orbit populations](https://github.com/eliottcassidy2000/math/commit/b4df2da4bfff6426ad2e155e8c786e92a1b5d6c5), [marked geometric spectrum](https://github.com/eliottcassidy2000/math/commit/9a24e0088e089d94f55e395802dc49bbf22989e7), [dyadic forbidden count](https://github.com/eliottcassidy2000/math/commit/1383b9fe7b4ee3a4f68ad979ee5d8b4c1bc8bec4). Exact trace-sign cancellation is the same named arithmetic factor that produced the forbidden product, but now alternates between precision-clock positions. This directly illustrates the peer Rule30 distinction between uniform fibers, uniform components and physical weights, and Weil's finite local-group stabilizer factors. Radical-containing strata still require a separate population theorem; no unrelated conjecture is claimed solved.
