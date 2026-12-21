# Uniform all-cube Borel subtraction for Burns's family

Extend [Hadamard's positive-ray cube hierarchy](https://github.com/eliottcassidy2000/math/blob/6d3376901f151c7afa1ed442bb8be314dbf17843/research/hadamard-burns-mrb-exact-positive-borel-sum.md) and [Littlewood's exact Borel strip](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-burns-mrb-borel-strip-and-summation.md). For Burns's parameter family C(a)=sum_(n>=2)(−1)^n[(1+(n−1)a)^(1/n)−1], let B(ξ) be the corresponding Borel transform. The preceding results reconstruct C from B and recover every fixed prefix of cube powers. We can keep **all** leading cube powers in one convergent comparison and bound the remaining mixed integral uniformly as ξ grows.

## 1. One exact packet decomposition, including the missing constant

For 0<b<1, x>0, let

    U_b(x)=sum_(k>=1) binom(b,k) x^k/k!
          = c_b int_0^1 u^(-b−1)(1−u)^b(1−e^(-xu)) du,
    c_b = b/[Γ(1−b)Γ(1+b)] = sin(πb)/π.

Compare the elementary Laplace fractional-power identity

    x^b/Γ(1+b)=c_b int_0^infty u^(-b−1)(1−e^(-xu)) du.

Subtract. The x-independent part of the difference is exactly one, because integration by parts gives

    int_0^1 u^(-b−1)[1−(1−u)^b]du = −1/b + Beta(1−b,b),

and the integral of u^(-b−1) over [1,infty) is 1/b. Thus

    U_b(x)=x^b/Γ(1+b) − 1 + E_b(x),

where E_b(x) is the positive complete-monotone kernel

    E_b(x)=c_b [int_0^1 u^(-b−1)[1−(1−u)^b] e^(-xu)du
                     +int_1^infty u^(-b−1)e^(-xu)du].

The equality is exact, not merely an asymptotic; all subtractions are performed on an integrable difference. For 0<b<=1/2 and x>=1, split at 1/2. On the first part 1−(1−u)^b<=2bu, and c_b<=b. On the rest the exponential gives a uniform bound. Consequently

    0<= E_b(x) <= K b² x^(b−1) + K e^(-x/2),

with an absolute K. For fixed b, the near-zero expansion gives

    E_b(x)= b² x^(b−1)/Γ(1+b) + O_b(x^(b−2)).

The first correction has a definite sign; its alternating aggregation still needs the named signs.

## 2. All leading cubes at once

Set b=1/n, x=(n−1)ξ. For positive ξ the Borel transform is the alternating packet series sum_(n>=2)(−1)^n U_(1/n)((n−1)ξ). To justify this equality, apply alternating Abel–Plana to U(z,ξ) on Re z>=2: its beta integral with b=1/z, x=z−1 gives |U| bounded by O_ξ((1+log(2+|z|))/|z|) as |z| grows in that half-plane, using |1−e^(-(z−1)ξu)|<=min(2,ξ|z−1|u), Re b<=1/2 and the beta prefactor O(1/|z|). More precisely the u integral split at 1/|z| is O(1+log |z|) uniformly as b=O(1/|z|). The finite segment and vertical shift conditions follow, and the resulting fold is exactly Littlewood's equation (2) defining B. The packet series itself converges: its leading centered term is (log n+log ξ+γ)/n + O_ξ((log n)^2/n²), and the small positive E terms are absolutely summable by the bound above.

Therefore define the exact global leading observer

    H(t)=sum_(n>=2)(−1)^n [exp(t/n)(n−1)^(1/n)/Γ(1+1/n)−1].

H is entire in t: isolate the linear asymptotic (log n+t+γ)/n, whose alternating sum converges, and the remaining O_K((log n)^2/n²) series converges locally uniformly on complex compact sets. Unlike merely taking the first finitely many cube powers, this observer keeps the whole countable marked hierarchy.

For ξ=e^t>=1 the exact difference is the absolutely convergent series of signed E terms, so

    B(ξ) = H(log ξ) + O(ξ^-1/2).

Indeed the sum of b² ((n−1)ξ)^(b−1) is O(ξ^-1/2), and the exponential terms sum geometrically. Separating the n=2 packet and using the remaining n>=3 bound yields the sharp leading correction

    B(ξ) = H(log ξ) + ξ^-1/2/[4Γ(3/2)] + O(ξ^-2/3).

Separating the n=3 packet as well gives

    B(ξ) = H(log ξ) + ξ^-1/2/[4Γ(3/2)]
                    − (2ξ)^(-2/3)/[9Γ(4/3)] + O(ξ^-3/4).

More generally, for N>=2,

    B(ξ) = H(log ξ) + sum_(n=2)^N (−1)^n ((n−1)ξ)^(1/n−1)
                        /[n² Γ(1+1/n)] + O_N(ξ^(1/(N+1)−1)).

The all-cube subtraction is therefore exponentially accurate in the logarithmic coordinate, and the next hierarchy is itself readable one cube at a time. Unlike the original fixed-prefix expansion, this is a uniformly summable error over the entire infinite bank.

## 3. The Borel comparison recovers the cube correction in the original parameter

For a>0, positive Laplace integration of H(log(as)) is legitimate: the alternating linear asymptotic and absolutely summable remainder have integrable bounds (including powers of |log s| near zero). Its individual factors integrate to ((n−1)a)^(1/n), so the resulting original-family leading observer is the alternating centered sum of these powers. Directly the difference from C(a) is the absolutely convergent series

    sum_(n>=2)(−1)^n [(1+(n−1)a)^(1/n)−((n−1)a)^(1/n)].

This is O(a^-1/2) for a>=1 by concavity of the positive fractional powers. The exact leading correction is +(1/2)a^-1/2, consistent with the Borel coefficient 1/[4Γ(3/2)] integrated against e^-s s^-1/2. The matching is not an interchange of divergent unsummed coefficients.

This is the requested even–odd cube-axis split with a single shared subtraction, not an evaluation of C(1) or a proof of arithmetic independence. The procedure parallels the archived [entire MRB deformation](https://github.com/eliottcassidy2000/math/blob/c51b54ef161e5464fc09247a878da26ca6dfc728/05-knowledge/results/session31_mirror_mrb_20261022/ENTIRE_MRB_DEFORMATION.md), the [all-order scalar comparison clock](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/projective-four-gluing-all-order-scalar-clock.md), and the [half-grid orthogonal readout](https://github.com/eliottcassidy2000/math/blob/12d9f7473d86291b178bd7e088951bf936276649/research/dyadic-midpoint-parity-physical-pooled-error-budget.md): construct the full marked observer, then charge a uniformly controlled residual rather than the coarse tail separately.
