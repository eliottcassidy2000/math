# Exact totient mass for two signed divisors, and arbitrarily slowly growing Erdős–Straus windows

**Result.** Write L = log log X. Let M=M(X) tend to infinity as slowly as desired with M ≤ (log X)^A for fixed A>0. For some absolute c>0, all but O_A(X exp(−c L (log M)^3)) primes in [X,2X] have a solution whose smallest denominator x satisfies 0<4x−p≤M, if M≤log X. In particular the window can grow arbitrarily slowly and still serve a relative density-one set of primes. For general fixed A the same order holds with a constant depending on A. This is not an all-prime proof or an improvement for the unrestricted exceptional set.

This sharpens the [two-divisor quartic argument](https://github.com/eliottcassidy2000/math/blob/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed/research/erdos-straus-short-window-rational-divisor-quartic-sieve.md) and complements the [band adaptation](https://github.com/eliottcassidy2000/abstract-structures/commit/bf44bb3e82da17ead005ecd1df8efd19881a125c). In particular the exact totient-weighted multiplier before the modulus and auxiliary-prime cutoffs is **6/(7 ζ(3))**, not the unweighted coprime-pair constant 1/ζ(2). These are forbidden-residue masses, not counts or moments of distinct successful denominators.

## Two sidecars: reduced fraction and row

For p=1 mod 4, m=3 mod 4, use x=(p+m)/4. Freeze a cell r modulo B=4 lcm(1,...,P), where P=floor((log X)^(1−η)) and 0<η<1 is fixed. A coprime pair a,b≤P is eligible if m=−r mod 4ab; then ab|x. Cells nonunit modulo B contain no primes in [X,2X]. For an auxiliary prime q>M+P, if q|x and q=−b/a mod m then D=pxqa/b and D'=pxb/(qa) are integer factors of (px)^2. Both are −px mod m, so y=(px+D)/m, z=(px+D')/m are the required integers and exceed x. This is the [Elsholtz–Tao factorization](https://arxiv.org/pdf/1107.1010#page=12) with the signed factor allocation frozen before the auxiliary sieve. For p=3 mod 4 use the explicit solution with m=1.

At row m≥3 use a,b≤min(P,floor(sqrt(m/3))). The signed ratios are distinct as classes mod m because a nonzero cross-difference has absolute value <m. For fixed q the forbidden p residues −m mod q are distinct across rows since q>M. Conditional on the fixed cell, these disjointness statements are in *opposite* summation orders.

## Exact row weight

Let C(d)=prod over primes l not dividing d of (1+1/[l(l−1)]). For r a unit mod B, d=4ab|B and 3≤H≤J≤2H, uniformly in d,r,
    
    sum_(H≤m<J, m=−r mod d) 1/φ(m)
       = C(d)/d log(J/H) + O(log(2H)/H).

Proof: expand m/φ(m)=sum_{v|m} μ²(v)/φ(v), retaining only v coprime to d. Over [H,u) count the resulting CRT progression as (u−H)/(dv)+O(1). The total rounding error is O(log(2u)) since sum_{v≤u}1/φ(v)=O(log(2u)) (expand it once by the same divisor identity). The tail sum_{v>u}1/[vφ(v)]=O(log(2u)/u) follows by partial summation. A second partial summation gives the display.

For S→∞, the harmonic sum of C(4ab) over coprime a,b≤S is
     
    sum C(4ab)/(ab) = K (log S)^2 + O(log(2S)),
    K = 6/(7 ζ(3)).

Indeed divide the weight by C(4), set t_l=(1+1/[l(l−1)])^(−1) for odd l and t_2=1. At prime l the weight across the two exponents has generating series 1+t_l(X/(1−X)+Y/(1−Y)). After removing the two harmonic poles, its polynomial is 1+(t_l−1)(X+Y)+(1−2t_l)XY. The corresponding convolution coefficients have absolutely convergent harmonic sum, even with the square of the logarithm of their support: each large-prime contribution is O((1+log l)^2/l²). Summing the two remaining harmonics gives the error and the leading product, including truncation errors by the logarithmic moments. At odd l, restoring the factor from C(4) turns the Euler factor into 1−l^(−3); at 2 it stays 3/4. This proves K exactly.

Sum over dyadic [H,J) with J≤2H, capping the rectangle at floor(sqrt(H/3)) or floor(sqrt(J/3)), and also at P. The endpoint log cutoffs differ by O(1); the two bounds for each dyadic band's row mass agree to O(log(2H)), using the progression formula (at most O(H) pairs). Thus the exact total row weight, uniformly in the cell, is
     
    (K/4) integral_0^log M min(t/2, log P)^2 dt + O((1+log M)^2).

Rounding M or changing an end row affects only the last dyadic error. For M≤log X and fixed η<1/2, this is (K/48)(log M)^3 + O((1+log M)^2).

## Sieve and scope

Take auxiliary primes q in (Y,Z] with Y=exp((log X)^ε), Z=exp(log X/L^6), for fixed 0<ε<1. [Siegel–Walfisz, Montgomery–Vaughan Cor. 11.19](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=24), plus partial summation, multiplies the displayed row weight by log log Z−log log Y=(1−ε)L−6 log L, up to o(1) total error. Uniformity follows from m≤(log Y)^(A/ε) and the polylogarithmic number of pair/row classes. Denote this exact raw mass by μ_r. In particular for M≤log X,
     
    μ_r ∼ (1−ε) L (log M)^3 /(56 ζ(3)), uniformly in r.

For fixed A and M=(log X)^A, the coefficient of L^4 is (1−ε)(K/4) integral_0^A min(u/2,1−η)^2 du. For the small windows above, choose any fixed c<1/(56 ζ(3)), then take ε sufficiently small. Upper Bonferroni (even k=C_A L(1+log M)^3, rounded) bounds independent survival by exp(−μ_r) plus at most μ_r^(k+1)/(k+1)!; k can make the latter below exp(−2μ_r) despite variation in r. CRT rounding sums to at most B(1+(M+1)Z)^k=X^o(1), since B≤4P^P, k=O_A(L^4), and k log Z=O_A(log X/L²). The main cell prefactors sum to at most X. Thus the bound counts surviving integers in prime-eligible cells without needing prime distribution of p in combined CRT moduli. In the arbitrarily slow case the exceptional bound is o(X/log X) because log M→∞.

## Archive bridge and verification

The [March odd-cycle independence polynomial](https://github.com/eliottcassidy2000/math/blob/131e9a0312c90813a75e809c5ce2a4c423047fac/05-knowledge/results/deep_connections_89b.out) gives two orientations per occupied object. The [growing signed packet](https://github.com/eliottcassidy2000/math/commit/6ed39b48c9d92ce68b1816f9450703abdaa652ba) has the same two choices on an occupied prime but pays for its product with the other occupied primes, rather than for graph disjointness. Removing the two harmonic poles exposes the residual local obstruction, the 1−l^(−3) factor; simply copying the tournament evaluation does not compute this constant.

Finite checks: 564,079 exact collision and odd-prime Euler-factor checks in sample cells and rectangles; these establish neither the asymptotic nor existence for all primes. The separate signed-packet replay found p=397,x=114,m=59 (a,b,q)=(3,2,19), giving y=22629 and z=794 by exact arithmetic. This row misses all three unweighted single-prime targets and the tested square-divisor chart with q>s. The analytic count includes many other rows and does not presume uniqueness.
