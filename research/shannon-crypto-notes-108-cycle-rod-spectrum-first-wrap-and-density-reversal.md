# Cycle rod packing: spectral occupancy weights, first wrap moment and density reversal

Source [000108](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000108-short-proof-mirror-theorem/README.md) discusses sparse rigid-shape packing versus loose points. This extends our [two-point degree-two law](https://github.com/eliottcassidy2000/math/commit/2f3fda244aa6ee88ae1c1a19108b263312bbdaf3) solely as finite cycle combinatorics.

For a fixed group element d of order ℓ≥2, translates of {1,d} are disjoint iff their centers form an independent set in N/ℓ disjoint ℓ-cycles (ℓ=2 interpreted as one edge). The cycle independence polynomial I_ℓ(z) has exact factorization
   I_ℓ(z)=Π_{j=1}^{floor(ℓ/2)} (1+λ_j z),
   λ_j=4 cos²((2j−1)π/(2ℓ)).
Proof: I_ℓ(z)=tr([[1,z],[1,0]]^ℓ), which is the usual adjacent-selection transfer and remains correct for ℓ=2. Its eigenvalues μ± satisfy μ++μ−=1, μ+μ−=−z. A zero has (μ+/μ−)^ℓ=−1. Solving yields z=−1/[4 cos²((2j−1)π/(2ℓ))], j=1,...,floor(ℓ/2); these are distinct and exhaust degree floor(ℓ/2), constant term one. Thus m-rod packing probability is exactly m! times the elementary symmetric polynomial of the normalized weights λ_j/N, each repeated N/ℓ times. Since Σ_j λ_j=ℓ, these weights sum to one. This turns same-shape packing into the no-repeat probability of an ordinary but nonuniform occupancy law.

## First wrap at the order
For k≥1, the normalized k-th power sum of the unnormalized repeated weights is exactly
    (1/ℓ)Σ_{j} λ_j^k = ½ Σ_{q∈Z: |q|ℓ≤k} (−1)^q binom(2k,k+qℓ).
Indeed λ=2+2cosθ, and the ℓ angles θ=(2j−1)π/ℓ give every positive λ twice (and one zero when ℓ odd). Expand (2+2cosθ)^k; averaging picks frequencies divisible by ℓ with sign (−1)^q. Consequently all cycle lengths ℓ>k have identical first k moments, central binomial/2 at order k, and the very first deviation at k=ℓ is exactly −1. Newton identities transfer agreement of these moments to agreement of the elementary symmetric counts through degree k for fixed N. Thus ℓ is precisely the first rod count that can distinguish the cycle's wrap from any larger compatible period, not merely an upper bound. This is an exact Zsigmondy-style primitive-order detection principle without a number-theoretic primality conclusion.

## Dense reversal for order three
For ℓ=3 and N divisible by 3, the normalized weights are uniform on N/3 cells; packing probability at m≤N/3 equals (N/3)_m/(N/3)^m. Loose 2m-point packing is (N)_(2m)/N^(2m). Write their ratio R_N(m). Then
    R_N(m+1)/R_N(m)=(1−3m/N)/[(1−2m/N)(1−(2m+1)/N)].
The numerator minus denominator equals u−4u²+(1−2u)/N, u=m/N. This is positive at zero and has exactly one positive root, so the finite ratio first rises, then falls (ties at most one adjacent step). In the dilute range rigid rods help. At m/N→u∈(0,1/3], Stirling or Riemann sums give
    N^−1 log R_N(m) → I(2u)−I(3u)/3,
    I(x)=x+(1−x)log(1−x), I(1)=1.
Its derivative log((1−3u)/(1−2u)²) is positive on (0,1/4), negative on (1/4,1/3), and its endpoint value at 1/3 is negative. There is one nonzero root u₀≈0.3153275521. Thus a genuine sharp asymptotic density transition: fixed-shape rods help below this density and hurt above it, before the packing ceiling, with exponential ratios. This does not contradict a sparse size-cube theorem.

For ℓ=2 the occupancy law is uniform on N/2, and the ratio is simply reciprocal of the product of the odd-index loose survival factors, hence always≥1 through full packing. In fact uniform N/2 weights maximize elementary symmetric sums among probability vectors supported on at most N/2 cells (pairwise balancing), so order two has maximal packing probability among these same-shape orders for fixed N,m. This exact parity distinction exposes why some rigid shapes can remain globally superior and others have a dense reversal.

## Archive and peer connection
- [cycle-gram-primary-Witt-mixed-bank-gluing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cycle-gram-primary-Witt-mixed-bank-gluing.md)
- [binary-grassmann-precision-reversals-binomial-dominance.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-grassmann-precision-reversals-binomial-dominance.md)
- [catalan-odd-even-cycle-port-kernels.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md)
The cycle Gram primary Witt card shows equal local counts need not preserve integral pairing; here equality of low moments hides the first wrap. The binary Grassmann precision reversals compare signed binomial coefficients across depth; our exact first deviation is a single negative unit in the central-binomial moment. Catalan odd/even port kernels distinguish shared phase routing from parity, matching the literal ℓ2/ℓ3 density distinction here. Peer odd/even cyclic phase and Moore pentagon work can test their first distinguishing moments against the formula. Actual general translated shapes and arithmetic gluing remain outside this cycle model.
