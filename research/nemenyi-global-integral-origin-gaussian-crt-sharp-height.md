# One integral Neményi origin across primes: a Gaussian CRT coset and sharp height

[The local central-moment test](https://github.com/eliottcassidy2000/math/blob/2985556ed09a1459cb9804fc0a87ab7f22de895b/research/nemenyi-intrinsic-central-period-ideal-and-material-invariance.md) and [Euler's Smith-coordinate optimization](https://github.com/eliottcassidy2000/abstract-structures/blob/78f895206536f2aa4c67b7e6d291cc00adaa3e9f/research/nemenyi-exact-origin-optimization-central-moment.md) allow independent local shifts. The new question is whether **one Gaussian-integer origin** serves prescribed depths at finitely many primes, and what Euclidean height it costs in the *original* plane.

Use the old J,I,K,t,E,U with t=I₀/J₀, E=I−tJ, U=K−t²J. Assume all marked data are Gaussian rationals integral locally at the tested primes, and J₀ is a unit there. Origins are w∈Z[i], with the real Euclidean height |w|. At each p fix a desired depth N_p (possibly the local optimum truncated at finite precision) in S_p^n/R_p conj(J). Do not impose rotation first: the issue is the best actual origin for the central read.

## The reference eliminates the quotient ambiguity

Since E₀=0, the difference between two shifts has zero reference entry. If 2(w−w')E becomes a multiple of conj(J) modulo p^N, that multiple must be zero mod p^N: check the unit entry of conj(J₀). Therefore the homogeneous condition governing differences of shifts is **exactly**
```
2(w−w')E_j ∈ p^N S_p for every j.
```
This is why the allowed difference lattice is a Gaussian **ideal**, although the quotient by the real line R_p conj(J) was not an S_p-module. For inhomogeneous checks, extract the unique length-N real multiple of conj(J) from the unit real coordinate of its reference entry (reject if the full reference entry does not match); the remaining conditions are ordinary simultaneous congruences in the Gaussian components. This is a concrete simplification of the two-column Smith problem in the presence of the marked unit reference.

For each Gaussian prime 𝔭 over p, normalize v_𝔭(p)=e_𝔭. Put r_𝔭=min_j v_𝔭(E_j) (∞ allowed). The allowed differences of two origins at p have valuation at least
```
m_𝔭=max(0,e_𝔭 N_p−v_𝔭(2)−r_𝔭).
```
In particular at a split prime the two conjugate exponents can be different. At 2 the ramified Gaussian uniformizer is 1+i, and multiplication by 2 costs two uniformizer steps. No coordinating Smith frame needs to be moved from one prime to another.

## One origin and its exact sharp archimedean envelope

If the inhomogeneous congruence is solvable at each tested p, it cuts out one local coset of the difference ideal just computed. CRT in Z[i] therefore gives a single coset
```
w₀ + α Z[i],             (α)=∏_(𝔭 tested) 𝔭^m_𝔭 .
```
Thus every finite bank of attainable local depths is attainable by one marked integral origin. For a bound H at infinity the exact remaining test is the distance from the origin to this coset. Divide w₀ by α, round the real and imaginary coordinates independently to the nearest integers, and multiply back. This gives the true minimum Euclidean height, not a bound via two unregistered scalar CRT solutions. In particular
```
min |w| ≤ |α|/sqrt(2) = sqrt(Norm(α)/2).
```
The bound is attained whenever 1+i divides α by taking the coset with representative α(1+i)/2, at the center of a fundamental square (and setting the formal target U equal to minus the origin correction at that representative). All other cosets have strictly smaller height if that center is not a Gaussian-integer translate. Unbounded local depths are **not** covered by this finite CRT statement.

A small sharp example uses p=2, N₂=3, J=(1,0), t=0, E=(0,1+i). The difference ideal is ((1+i)³); the optimal representative for the center coset has Euclidean height 2. Taking U=(0,4(1+i)) realizes the center coset, with w₀=−2. At the split prime 5, take E=(0,2+i) and N₅=3. The two exponents are 2 and 3, so the difference ideal has norm 5⁵, rather than a power of the rational modulus obtained by copying the worse scalar precision to both components.

## Relation to the archived arithmetic-tensor tests

- [Independent marked delays](https://github.com/eliottcassidy2000/math/blob/be5f2ebda05ed5f8b13187a7442b423452b07cb7/research/nemenyi-marked-period-tensor-two-independent-prime-power-delays.md) isolate the reference coordinate. Its vanishing on origin variations is the exact reason CRT acts on an ideal here, not on an arbitrary changing Smith basis.
- [Frame-height tradeoff](https://github.com/eliottcassidy2000/math/blob/db594917c98c703acb48d055f28c3e54d8cf491c/research/shtuka-classical-transport-exact-frame-height-tradeoff.md) shows that prime ledgers do not pay for reaching a suitable real frame. Here local attainability is deliberately followed by a separate, sharp Euclidean coset test.
- [Curried Euler and Zeckendorf seam](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) separates independent prime valuations from dependent within-prime coordinates. The Gaussian split/ramified exponents keep exactly the needed within-prime registration before glue.
- [Distinct-prime hexagon and repeated-prime square](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/prime_hexagon_integral_square_20261208/README.md): the finite distinct-prime gluing is coherent, while the two components over one rational prime must be compared in the right ring before even asking for a bound.

This is a finite formal pressure-moment origin theorem. It does not equate a physical real integral with a p-adic value, or bound all auxiliary sections in one fixed comparison object for Spec Z.
