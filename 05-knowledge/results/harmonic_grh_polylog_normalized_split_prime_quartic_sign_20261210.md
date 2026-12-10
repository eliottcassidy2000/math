# A normalized split-prime GRH sign at quartic knots with only polylogarithmic extra range

December 10, 2026. [Gauss's split-prime sign](grh_single_split_prime_sign_cubic_knots_20261210.md) replaces all characters dividing q by one reading of p≡1 mod q, with extra smoothing range exp(O(sqrt(log q))). Iterating a bounded-width central block instead gives **a factor polylog(q)** in the extra prime range and permits **integer quartic knots**. The filter is normalized at the fixed point s=3/4, so the constant size of the margin is not obtained by scaling the entire observation toward zero. As in the previous work this is a criterion, not a proof of the arithmetic sign. It complements the [generic Gaussian offset](dirichlet_grh_one_generic_offset_gaussian_mark_20261210.md): here the marks are prescribed and the sign eliminates the generic offset, at the cost of using Landau's singularity mechanism rather than anti-concentration.

Let C_q(X)=sum_(p≡1 mod q) log p·(1−p/X)_+. Use the dilation operator D_a C(X)=C(aX). For suitable absolute constants choose
    k = ceil(C log log(q+3)),
    N = ceil(C' 16^k [log(q+3)]²),
    r = (1+1/N)^4,
    K = ceil(L₀/log r)
with L₀ a sufficiently large fixed constant. Put
    B(s)=K^(-1) sum_(j=0)^(K−1) r^(j(s−1/2)),
    U(s)=(16^s−4)/4,
    H(s)=((16−16^s)/8) [U(s) B(s)/B(3/4)]^(2k).
Let S_q(X) be the finite dilation of C_q with multiplier H. Then RH for every primitive Dirichlet constituent of conductor dividing q, including zeta, is equivalent to
    S_q(m^4) + m²/2 ≥ 0
for all sufficiently large integers m. The same holds when prime logs are rationally rounded within X^(-2) on a common binary grid. The furthest cutoff is
    16^(2k+1) r^[2k(K−1)] X = X exp(O(k)) = X (log(q+3))^O(1).
Naively there are O(k²K) dilations; grouping duplicate terms can only reduce this. All operator coefficients and sites are rational: r^(j/2) and r^(j/4) are rational, hence so is B(3/4).

## Amplify the central filter, not the logarithmic support of one average

On Re s=1/2, |U(s)|≤min(2, |γ|log 16). For |γ|≤N, the geometric average satisfies |B(s)|≤min(1,C₀/(L₀ |γ|)), using sin bounded below by a constant times its argument on [0,2] and log r≤4/N. Thus sup of |U(s) B(s)| in this entire band is at most C₁/L₀. Choose L₀ making that at most 1/2; B(3/4)≥1. Since (16−16^s)/8 is uniformly bounded on the critical line, the low-band multiplier is O(4^(−k)). Above N use |U B/B(3/4)|≤2, hence the high-band multiplier is O(4^k).

Apply the same uniform constituent zero-count estimates as the cubic criterion. On GRH the absolute sum of normalized Riesz residues is
    ≪ 4^(−k) log(q+3) + 4^k log(q(N+2))/N.
Take C,C' large enough to make it ≤1/8. The bound is unchanged by averaging all characters. Pole and square-bias removal are exact: H(1)=H(1/2)=0. On 1/2<Re s<1, the geometric sum is never zero because |r^(s−1/2)|>1; the two other roots lie on strip boundaries. H(s)>0 along the open real strip, and H(3/4)=1. This retains every off-line pole and gives the correct negative sign at real exceptional zeros. Passing from the prime-power ramp to the prime ramp on GRH is o_q(sqrt X), as in the cubic proof: the sole main square term is a constant times sqrt X and is killed by H, and higher powers are O_q(X^(1/3)log² X). Hence the forward sign holds at all large real X with the fixed margin.

## Quartic interpolation needs only an upper sieve bound

At X=m^4 neighboring gaps have width h≍X^(3/4). Multiplying a single term C_q(aX) by X gives a piecewise-linear ramp sum with knots p/a. Its difference from the chord is at most h times the sum of log p for those knots in the interval. By [Montgomery–Vaughan's Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), even all primes in that interval number O_a(h/log h). Their total log weight is O_a(h); therefore after dividing by X the chord error is O_a(h²/X)=O_a(sqrt X). The fixed filter at a given q only changes the constant. The chord error of X^(3/2)/2 is smaller after dividing by X. Rounding the logs at each knot costs O_q(1), which is also harmless in this interpolation. Thus the eventual quartic signs imply eventual real positivity of S_q(X)+M_q sqrt X for some finite M_q, even though the *tested* compensation at each knot is just half a unit on the sqrt X scale.

The cutoff Mellin transform in Re s>1/2 is H(s)/[s(s+1) φ(q)] times the sum of the logarithmic derivatives −L'/L, up to holomorphic prime-power and bounded-range terms. Multiplicities from different constituents add and cannot cancel at a zero. The added compensator M_q sqrt X introduces no singularity to the right of 1/2. If any off-line pole existed there, Landau's theorem forces a real singularity at the convergence abscissa of the nonnegative real tail; real zero poles have negative residues, impossible from the right. Functional equations recover the other half. This is precisely the cubic criterion's converse, but with quartic sampling and polylogarithmic filter range.
