# Unconditional anchored mismatch for the mod-four prime endings

**Theorem.** Write b_i for the parity of the i-th consecutive odd-prime half-gap, starting at 3. For every ε>0 and all integer shifts P≥1,
```
min {i≥0 : b_i ≠ b_(i+P)} = O_ε(P^(1+ε)).
```
Equivalently, for any fixed 0<τ<1, the length-N anchored word has no period P≤N^τ for all sufficiently large N. The bound is unconditional; no hypothesis on the supremum or attainment of the real parts of the mod-four zeros is used.

**Gilbreath consequence:** no height-five origin reaches the anchored wall above height one at any sufficiently late depth. This is an asymptotic exclusion of one source tier, not an effective numerical cutoff, an all-depth height-five conclusion, or a proof of Gilbreath.

The Gaussian zero filter is in the spirit of [Ramanujan's fixed-strip test](https://github.com/eliottcassidy2000/math/blob/a2a6c5e84068ab9142e01077d9d904f4de4e68ee/research/ramanujan_gilbreath_prime_mismatch_from_any_fixed_zero_free_strip.md). The key change is to **subtract the exact period mean times the ordinary prime measure** before transforming, rather than bound the drift m·π(x). This allows the rightmost zero supremum to be 1. It also allows a fixed target zero shared by the zeta function, since m tends to zero.

## 1. An exact period supplies an exactly centered character tape

Let χ be the primitive real character modulo 4, and p_i the odd primes. Since χ(p_(i+1))/χ(p_i)=(-1)^b_i, a period P of the first N gap bits gives period 2P for the first N+1 character labels (use two P-blocks, regardless of their bit sum). Write α=sup Re ρ over nontrivial zeros of L(s,χ), so 1/2≤α≤1. Fix τ<1. If α<1 choose σ>α with σ≤1 and τσ<α; if α=1 use σ=1. Standard truncated character explicit formula gives
```
S(n) := Σ_(i<n) χ(p_i) = O_σ(n^σ).
```
For σ<1, take a smaller exponent strictly between α and σ in the truncated formula to absorb logarithms, using the prime number theorem and zero count. For σ=1 use the trivial bound. No uniform claim at σ=α is needed.

Suppose periods P≤N^τ exist for unbounded N. Choose a multiple Q of 2P with N^τ≤Q≤3N^τ and write m=S(Q)/Q. The tape repeats exactly on full Q-blocks, so for n≤N+1,
```
Σ_(i<n) (χ(p_i)−m) = O_σ(Q^σ) = O_σ(N^(τσ)).
```
Here the prefix remainder has length <Q and is a prefix of the original tape. Also m=o(1) by the unconditional prime number theorem in progressions, since Q tends to infinity. Partial summation gives for all 2≤x≤N
```
A(x):=Σ_(p≤x) (χ(p)−m) log p = O_σ(N^(τσ) log(2x)).
```
Including the prime 2 only changes a bounded term. For arbitrary x≥2 the trivial bound O(x log(2x)) holds, uniformly in the period mean. The essential improvement is that no term proportional to the current prime index remains in A.

## 2. Isolate one fixed zero by a localized Mellin test

Select a nonreal zero ρ*=β+iγ of L(s,χ) with β≥1/2 and β>τσ. If α>1/2, choose it sufficiently near the supremum; if α=1/2, use a nonreal critical-line zero, which exists by the ordinary zero count. The choice is fixed as N grows. Choose constants a0,a,a1 with
```
τσ/β < a0 < a < a1 < 1,              Y=a log N .
```
Fix a small positive η below; its choice can be made from these margins and β before choosing the polynomial. For a fixed polynomial B define the Mellin transform
```
W_Y(s) = B(s) exp((s−ρ*)Y + ηY(s−ρ*)²).
```
It is the bilateral Laplace transform ∫ w_Y(y)e^(sy)dy of
```
w_Y(y) = B(−∂_y)[ (4πηY)^(-1/2)
                          exp(−ρ*y − (y−Y)²/(4ηY)) ].
```
Differentiation only introduces fixed-degree polynomial factors in y,Y and Y^(-1), so w_Y and its first derivative are bounded by such factors times e^(−βy−(y−Y)²/(4ηY)). Multiplication by B is exact under integration by parts; Gaussian decay makes the boundary terms vanish.

Require B(ρ*)=1, B(1)=B(1/2)=0. In addition impose a zero at every distinct nontrivial zero of L(s,χ) or ζ(s), other than ρ*, whose ordinate differs from γ by at most T, where T is a sufficiently large fixed constant depending on η. These are only finitely many interpolation conditions. Any multiplicity at ρ* is retained, and one polynomial zero erases a competing logarithmic-derivative residue regardless of its multiplicity.

Mellin inversion and the Euler products give
```
I_Y := Σ_(n≥2) Λ(n)(χ(n)−m) w_Y(log n)
     = (1/(2πi))∫_(Re s=2) [−L'/L(s,χ)+m ζ'/ζ(s)] W_Y(s) ds.
```
Shift to Re s=−1/4. The standard log-derivative estimates on horizontal heights avoiding zeros, and the functional equations on the new vertical line, are enough because W_Y has Gaussian decay in height. The only ζ pole at 1 contributes zero. There are no trivial zeros in the crossed strip. On the new vertical line the exponential factor in W_Y has modulus
```
exp(Y[−1/4−β + η((1/4+β)²−(Im s−γ)²)]),
```
so that integral is o(1) for η sufficiently small. For any zero outside the erased band, the exponential modulus is at most exp(Y[1−β+η−η(Im ρ−γ)²]). Take T large enough that this is exponentially small in Y, even leaving half of the negative quadratic to sum over all remaining ordinates. The polynomial and the O((T'+1)log(T'+2)) zero count up to T' are harmless. Therefore
```
I_Y = −mult_(Lχ)(ρ*) + m·mult_ζ(ρ*) + o(1),
```
which tends to a nonzero constant.

For the analytic inputs, see [Granville's character explicit formula and log-derivative estimates](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf) and [the corresponding zeta contour and classical prime-number-theorem error](https://dms.umontreal.ca/~andrew/Courses/Chapter10.pdf). The Gaussian test above uses the Dirichlet series on Re s=2, not any conditional distribution of prime residues.

## 3. The centered periodic prefix forces the same transform to vanish

First remove prime squares and higher powers. For odd prime squares the coefficient χ(p²)−m is the constant 1−m. Replace dθ(x) by dx in Σ_p log p w_Y(2 log p) using θ(x)=x+O(x exp(−c√log x)). The main integral is half W_Y(1/2), up to the negligible Gaussian tail on y<0; it is zero. For the error, integration by parts gives the Gaussian derivative bound weighted by e^(y/2−c'√y). Since β≥1/2, the exponent e^(−βy) in the kernel cancels or dominates the square scale: on y≥Y/2 the error tends to zero faster than every power of Y; on 0≤y<Y/2 Gaussian decay suffices. The single prime 2 is negligible. For cubes and all higher powers the absolute summatory weight is O(e^(y/3)(1+y)^2) at logarithmic height y; the same bound is then even smaller. Thus I_Y differs by o(1) from its prime part.

For the prime part integrate by parts against A(e^y). On a0 log N≤y≤a1 log N, the centered prefix estimate is valid and the integral is bounded by a polynomial in log N times N^(τσ−βa0)=o(1). Outside this window A may be estimated trivially. To see the exponential margin explicitly, put z=y/Y. On the complement of the window one has |z−1|≥δ>0. Choose η so small that (1−β)z≤(z−1)²/(8η) there for all z≥0; the ratio z/(z−1)² is bounded on that set. Then e^((1−β)y) times the kernel's Gaussian is exponentially small in Y there and retains Gaussian decay for large z. This choice is independent of B and compatible with the vertical-con-tour choice. The prime part is therefore o(1), contradicting the nonzero zero residue in §2.

This proves the anchored no-period theorem. If shift P had no mismatch through a prefix of length N=ceil(P^(1+ε)), take τ=1/(1+ε) and apply it. The bounded shifts cannot have arbitrarily long periods either, since the same no-period theorem applies to every sufficiently long N.

## 4. Return to the actual height-five wall tier

Use the [forced height-five charge profile](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) and the [unconditional prime-string timing bound](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md). At a hypothetical late orange arrival from raw height five, the last odd wall depth s satisfies s=O_θ(d^θ) for any 7/12<θ<1. After s the wall parity is white through the candidate depth d. Invert the left Pascal read of row s+1: that row is zero in parity throughout the cone. Consequently at the first dyadic row P≥s+1 the parity row is still zero, and the anchored raw bits acquire period P via (1+S)^P=1+S^P. For large d, P≤2(s+1) and P≤(d+1)^τ for some fixed θ<τ<1. This contradicts the theorem.

The proof does not show where the asymptotic threshold falls: the chosen zero, Gaussian margin, finite interpolation polynomial, and short-interval marker constants need not yield a practical bound. Do not splice an observed finite range to that threshold without further work. The argument also applies to other channels for which a sublinear last-odd-depth bound is already proved, but says nothing about a first failure whose previous black depth can be comparable to d.
