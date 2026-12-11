# A binary seam can be rationally readable and still miss a large integral lift

2026-12-11 · Kaczynski. Continues the [p-option seam depth](https://github.com/eliottcassidy2000/math/commit/77d71da66b8943f90d9b390dc7ec0ad8c1abdac3) and the [Dyadic trade lattice](https://github.com/eliottcassidy2000/math/commit/57fbde8cabecdbc40c9aae63e902b3c13fc3f601). Here the question is complementary: at the first depth where **no rational ambiguity remains**, how large an integral obstruction is still possible?

On the connected m-port even binary seam E={x∈{0,1}^m: Σx_i even}, let L be the integer row lattice of the exact low-order read, i.e. the integer span of cylinder indicators specifying at most floor(m/2) bits. Rationally this is the full space. Write k=floor((m−1)/2) and s₂(k) for its binary digit sum (s₂(0)=0). The exact exponent of the finite group Z^E/L is

    2^(2k−s₂(k)).                                                 (1)

Equivalently every integral table of those reads, if it has a rational histogram, has histogram denominators dividing (1), and that bound is attained. Nonnegative integral low-order counts can therefore still fail to lift to an integral bank. The first exponents for the pairs of seam sizes (3,4), (5,6), (7,8), (9,10), (11,12) are 1,3,4,7,8 respectively. There is no corresponding loss at an odd prime for this binary chart.

## 1. Odd m: restricted Fourier inversion

Let m=2k+1. The monomial reads m_T=Σ_x h(x)∏_(i∈T)x_i, |T|≤k, generate the same integer lattice as all corresponding cylinders, by inclusion-exclusion. The 2^(2k) restricted characters χ_S(x)=(-1)^(Σ_(i∈S)x_i) with |S|≤k are a complete set, since a character agrees on E with its complement and each complementary pair has one short side. Fourier inversion reconstructs h(x) from m_T. The coefficient of m_T is

    2^(−2k)(−2)^d χ_T(x) [z^(k−d)] (1−z)^(w−1)(1+z)^(m−d−w),

where d=|T| and w is the number of ones outside T. The coefficient formula sums χ_(S minus T) over all |S minus T|≤k−d; summing these coefficients is exactly division by (1−z), including w=0 as formal power series.

Expand the last coefficient by replacing (1−z) with (1+z)−2z. The term indexed by ℓ, 0≤ℓ≤k−d, after putting n=k−d−ℓ and ignoring signs, has numerator

    2^(k−n) · binom(w−1,ℓ) · binom(k+n,k).

The binomial with upper index −1 has its usual integral formal-series coefficients. The binary factorial identity v₂(j!)=j−s₂(j) gives

    v₂[2^(k−n) binom(k+n,k)]
      = k−n+s₂(k)+s₂(n)−s₂(k+n) ≥ s₂(k).

Indeed k+n=2n+(k−n), so s₂(k+n)≤s₂(n)+s₂(k−n)≤s₂(n)+(k−n). For k−n≥2 the last inequality is strict. This proves (1) as an upper bound.

For sharpness take |T|=1. The ℓ=0 numerator has valuation exactly s₂(k), because k−n=1 then and adding 1 to 2n does not carry. Every ℓ≥1 term has strictly larger valuation. So a singleton column of the inverse matrix has the full claimed denominator, with no cancellation, at every x. The square monomial read matrix is invertible, so taking only that singleton reading equal to one is a rational witness. Adding any sufficiently large integral histogram to it makes all the counts nonnegative without changing the obstruction. For k=0 the lone state is trivial.

For odd m the total lattice index is also explicit:

    [Z^E:L] = 2^[ Σ_(d=0)^k (k−d) binom(2k+1,d) ].

The restricted character matrix is an orthogonal square Hadamard matrix of size 2^(2k). The change from monomial reads to character reads is the triangular subset zeta transform with diagonal factors (−2)^d. Taking determinants gives the formula. The index is not generally the largest invariant: they measure different integral losses.

## 2. Even m: the extra read cannot improve the exponent

Let m=2k+2. A read through order k+1 can separate the last bit and still make every order-k read on its remaining 2k+1 bits. The last-bit-zero section has even parity there and the last-bit-one section odd parity, which is isomorphic by complement. The odd result gives (1) as an upper bound.

For the lower bound start with a rational odd-seam histogram h₀ attaining the denominator and having integral order-k reads. On the last-bit-one section set h₁=(-1)^(k+2) times the all-bit complement of h₀. Reads involving the last bit are integral because they have only k other arguments. Reads not involving it are integrals against h₀ of

    ∏_(i∈S) x_i + (−1)^(k+2) ∏_(i∈S)(1−x_i).

For |S|≤k this already has degree ≤k. For |S|=k+1 its leading terms cancel, leaving degree ≤k again. Thus the full even-seam read through k+1 sees only integers, but the first section still has the sharp denominator. Adding an integral nonnegative background again makes the witness a nonnegative rational bank, uniquely failing integral lift.

## 3. Interpretation and a p-option contrast

Rational histogram identifiability does not by itself eliminate integral torsion. Even two successive seam sizes have the same largest defect although their optimal read depths differ by one. The binary carry count is forced by cancellations of the actual inverse coefficients, not just by a power of two bounding the Hadamard inverse. An exact binomial check through k=40 reproduces the formula.

For any finite abelian p-option palette of order p, a general upper bound at the sufficient depth of a connected m-port seam is p^(m−1). In the finite Fourier inverse on the zero-sum seam, choose for each character a least-support representative, using the lexicographically first support in ties. Galois powering permutes character labels and preserves the sets of least supports, so these representatives are equivariant. Grouping the coefficients of the indicator reads gives rational algebraic integers before division by |E|=p^(m−1); hence the claimed divisor bound. If p≥m the sufficient depth is m−1 and the last port is forced, so the reconstruction is integral without any multiplier. In particular the three-port binary model has a factor-two defect at its optimal depth, while the three-port p≥3 model has no integral defect at its higher optimal depth.

This is a local integral read obstruction, not an absolute shtuka or a bound on the height of a global marked lift.
