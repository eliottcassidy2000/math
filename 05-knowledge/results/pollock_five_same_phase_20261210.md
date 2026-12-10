# Five tetrahedra with one dyadic phase: a power-saving exceptional set

**Theorem.** Fix a power of two R (including R=1). For every epsilon>0, all but O_(R,epsilon)(X^(29/30+epsilon)) positive integers N≤X are sums of **five positive tetrahedral numbers**, all with their centered indices in a single phase 2c modulo 2R. The phase c is determined by N modulo R. This is an almost-all theorem, not a proof of [the pinned Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The proof revisits the repository's [six-term dyadic phase argument](tetrahedral_six_dyadic_phase_almost_all_20261204/README.md). One squared Weyl sum, not two, suffices for the Bessel step; the singular series remains absolutely convergent at the five-variable threshold. The old [June Pollock completeness lens](../../04-computation/pollock_via_additive_basis_dp_kps3.py) distinguishes bulk density from exact support, a distinction the final bound still respects. This note does not claim priority for the unrestricted almost-all question.

## The one-phase restriction

Write Θ(v)=(v³−v)/6, so Θ(v) is the tetrahedral number with ordinary index v−1. Put f(x)=4x³−x; then Θ(2x)=f(x)/3. For every fixed R the map f is a permutation mod R because f(x)−f(y)=(x−y)(4(x²+xy+y²)−1), with odd second factor. There is exactly one c mod R with 5f(c)≡3N mod R, since 5 is odd. Use its representative 0≤c<R. Set

    G(y)=(f(Ry+c)−f(c))/R
        =4R² y³+12Rc y²+(12c²−1)y,
    M=(3N−5f(c))/R.

Then M is a multiple of 3, and it is enough to solve Σ_(i=1)^5 G(y_i)=M in positive y_i. With P=floor(X^(1/3)) and X<N≤2X we look in [1,P]^5.

## Local densities, uniformly positive

Put C(q,a)=Σ_(y mod q) e(aG(y)/q), e(t)=exp(2πit). The dyadic local density is exactly 1: G has unit linear coefficient and all higher coefficients are even, so G is a permutation on every 2-power quotient. Mod 3, G vanishes identically (both f values vanish mod 3, and R is a unit). Its formal derivative is 12(Ry+c)²−1, a 3-adic unit. On each fixed residue mod 3, G/3 therefore gives a digit-by-digit bijection to Z_3: G(j+3z)/3 is a translated polynomial with unit linear coefficient and higher coefficients divisible by 3. The local density at 3 is exactly 3 for 3|M.

For p≥5 the leading coefficient 4R² is a unit and the prime-modulus Weil bound gives |C(p,a)|≤2√p for p∤a. For p^l with l≥2 the stationary roots of G' are simple: G''=24R(Ry+c) is nonzero at each root mod p. For l=2k, sum the last k digits first to force G'(y)=0 mod p^k, then use at most two stationary classes. For l=2k+1, k≥1, sum last k digits to impose the same condition; the middle digit of each stationary class contributes a quadratic Gauss sum of modulus √p. It follows that |C(p^l,a)|≤2p^(l/2). At 2 and 3 the unit derivative makes C(p^l,a)=0 for l≥2 by summing the last digit. Multiplicativity thus gives |C(q,a)|≪_(R,epsilon) q^(1/2+epsilon) for gcd(q,a)=1, so five normalized sums have q-th coefficient O_epsilon(q^(-3/2+epsilon)) after summing over a. The singular series has absolute convergence and tail O_epsilon(Q^(-1/2+epsilon)); its Euler factors are the normalized limiting congruence counts, by grouping the additive characters modulo p^l by conductor.

For small p≥5, fix the fifth residue to be nonsingular. The cubic image has size at least ceil(p/3), and its fourfold sum is all of F_p by Cauchy–Davenport: 4 ceil(p/3)−3≥p for p=5,7 and all p≥11. Thus every M has a nonsingular solution, contributing at least p^(-4) by Hensel lifting. For large p, orthogonality and five Weil bounds give p^4+O(p^(5/2)) mod-p representations uniformly in M. At most 2^5 are singular. Nonsingular lifting gives a factor at least 1−O(p^(-3/2)), which has a uniformly positive product. Taking the finite minimum over c proves the required uniform lower bound.

## Five-factor minor arcs

Choose any small fixed δ>0 and Q=P^(1/5−δ). Let S(α)=Σ_(1≤y≤P)e(αG(y)). On the disjoint major arcs |α−a/q|≤Q/P³ with q≤Q, progression summation and replacement of lower-degree terms yield

    S(a/q+β) = q^(-1) C(q,a) V(β) + O_R(Q²),
    V(β) = ∫_0^P e(4R² β t³) dt.

For clarity, progression summation costs O_R(q(1+|β|P³)) and replacing the lower-degree terms in the integral costs O_R(|β|P³). The total major-arc measure is O(Q³/P³), so replacing five factors costs O_R(P Q⁵)=o(P²). Extend the series and integral; the series extension costs O_(R,epsilon)(P² Q^(-1/2+epsilon)) and the integral extension costs O_R(P² Q^(-2/3)), from |V(β)|≪_R P(1+P³|β|)^(-1/3). The singular integral is P² times the density at M/P³ of the sum of five pushforwards of uniform t∈[0,1] by 4R²t³. For the given N range this argument stays in a compact subset of (0,5·4R²); integrate over a fixed-radius neighborhood of the five equal positive coordinates, solving for the last coordinate with bounded Jacobian, to get a uniformly positive real factor. Consequently the major arcs contribute at least c_R P² for large X.

The classical [cubic Weyl bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa6/aa6410.pdf) gives sup_minor |S|≪_(R,epsilon) P^(1+epsilon)Q^(-1/4). Indeed approximate 4R²α by a reduced fraction with denominator q≤P³/Q and error at most Q/(qP³). If q≤Q/(4R²), α lies on a major arc; otherwise the standard Weyl parenthesis is O_R(1/Q).

The needed eighth moment is O_(R,epsilon)(P^(5+epsilon)). Here is the differencing proof for this inhomogeneous cubic. The fourth moment is O(P^(2+epsilon)): for nonzero G(x)−G(y)=m, x−y divides m and fixing a nonzero difference leaves a quadratic with nonzero leading coefficient; zero has only P pairs because G increases on the range. Expand |S|² by the difference h and use Cauchy across h to bound |S|⁴ by O(P³) plus O(P) times the second-difference sum with both shifts h,k nonzero (the terms with either shift zero cost O(P³)). A nonzero second-difference frequency m has shape hk(Ax+B(h,k)) with fixed nonzero A, so there are O_epsilon(P^epsilon) contributing triples by divisibility, while m=0 has O(P²). Integrate against |S|⁴, whose Fourier coefficients are nonnegative with sum P⁴ and constant coefficient O(P^(2+epsilon)). This gives the asserted eighth moment.

Bessel on the minor arc function 1_minor S^5 gives summed squared coefficients at most

    ∫_minor |S|^10 ≪_(R,epsilon) P^(7+epsilon) Q^(-1/2).

Compare with c_R²P⁴ for each unrepresented M. Hence O(P^(3+epsilon)Q^(-1/2)) exceptions; let δ be sufficiently small in terms of the final requested epsilon. This is O_(R,epsilon)(X^(29/30+epsilon)). The map N↦M is injective separately in each of the R phase classes; sum these and then the dyadic X intervals. The implied constants are not uniform in R.

## Exact dyadic check on the unrestricted equation

The unconditioned local density is not automatically 1. With the centered index v Haar-uniform in Z_2, the even half pushes forward to uniform Z_2 by Θ(2u)=(4u³−u)/3. Each odd class v=4u±1 instead pushes forward to uniform 4Z_2, since Θ(4u±1)/4=(u±6u²+8u³)/3 is a permutation at every level. Thus for any arity s the normalized dyadic density of ΣΘ(v_i)=N is exactly

    1−2^(-s) + 2^(2−s) · 1_(4 divides N).

For five summands this gives 31/32 or 35/32. This adapts the local-vs-global separation of the repo's binary residue detectors: conditioning on a permutation branch removes the local fluctuation, not the global support problem. At 3, fixing any first centered digit gives a bijection onto Z_3, by writing Θ(j+3u)−Θ(j)=((3j²−1)u+9ju²+9u³)/2. So the unrestricted 3-adic density is exactly 1.

## Next proof checkpoint

The result leaves a sparse set of exceptions. The unresolved step is to either bound the single-target fivefold minor coefficient below the uniform major-arc main term or repair the exceptional targets without adding a sixth summand. Adding one fixed term or choosing another dyadic phase is not by itself such a repair. Separately, [Brady's octahedral theorem](https://doi.org/10.1112/jlms/jdv061) gives all N>exp(10^7) with seven summands; it does not settle the intervening finite range.
