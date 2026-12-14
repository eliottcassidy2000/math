# Quartic-log multiplicity of distinct near-quarter Erdős–Straus denominators

**Theorem.** Fix A>0 and put L=log log X. There are constants c_A,d_A>0 such that, outside O_A(X exp(−d_A L^4)) primes p in [X,2X], at least c_A L^4 **distinct** smallest denominators x of decompositions 4/p=1/x+1/y+1/z satisfy 0<4x−p≤(log X)^A. This holds on both odd residue classes. It is not a claim about the unrestricted problem or every prime.

This combines the [rational-divisor quartic sieve](https://github.com/eliottcassidy2000/math/blob/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed/research/erdos-straus-short-window-rational-divisor-quartic-sieve.md) with a distinct-row occupancy argument. The earlier [single-antipode moment law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) counts a different, smaller witness family. No Gaussian law is claimed here.

## Certificate and row measures

Choose 0<δ<min(1,A/3), S=floor((log X)^δ), H=ceil(3S³), M=floor((log X)^A), B=4 lcm(1,…,S). Work in any unit cell p=r mod B. For H≤m≤M, x=(p+m)/4, and coprime a,b≤S, consider the class m≡−r mod 4ab (so ab | x and gcd(ab,m)=1). Take an auxiliary prime Y<q≤Z with Y=exp(sqrt(log X)), Z=exp(log X/L^6) and q≡−b/a mod m. If additionally p≡−m mod q, then q | x. Put N=px and T=Nqa/b. Both T and N²/T are positive integers, since qab | x. For prime p in [X,2X], N is a unit mod m and both T and N²/T are −N mod m. Consequently (N+T)/m and (N+N²/T)/m are integer denominators strictly larger than x, and their reciprocals sum to m/N. The formula uses m≡−p mod 4, not a special class of p mod 4.

At fixed m the fractions b/a give distinct residues mod m: a cross-difference has absolute value <S²<m unless zero, and coprimality then identifies the pair. At fixed q, rows give distinct forbidden residues −m mod q because q>M. Give row m weight w_m equal to the sum of 1/q over its auxiliary primes (in this cell). Thus each subset of rows has exact additive weight equal to the sum over q of its number of associated residues divided by q.

The [Siegel–Walfisz estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) with partial summation gives reciprocal mass (L/2+O(log L))/φ(m) per class, with combined additive error o(1) uniformly in the cell; the moduli and number of classes are polylogarithmic and log Y=(log X)^(1/2). Using 1/φ(m)≥1/m, the total mass is bounded below by
```
(L/2+O(log L)) Σ_(a,b≤S; gcd(a,b)=1)
 [ log(M/H)/(4ab) + O(1/H) ] + o(1)  ≫_A L^4.
```
The progression sum follows from integral comparison in mesh 4ab, uniformly in the cell. The coprime harmonic sum is (log S)^2/ζ(2)+O(log S) by Möbius inversion; the combined progression error is O(S²/H). In contrast a single row weighs at most O(L S²/φ(m))+o(1)=o(1), uniformly. For the last step, φ(m)≥C m^(3/4) follows by factoring over primes: ℓ^(1/4)(1−1/ℓ)≥1 except for a fixed finite set of ℓ, and higher prime powers can only increase the corresponding factor.

## Randomly thin rows, not witnesses

Retain a common prefix of whole auxiliary primes until total weight first reaches λ=cL^4 for a small fixed c>0 depending only on A; overshoot is at most M/Y=o(1). Reduced row weights still satisfy max_m w_m=o(1). For any subset J of rows, let μ_J=Σ_(m∈J)w_m. In [X,2X]∩{p≡r mod B}, upper Bonferroni at even k=ceil_even(C_A L^4) bounds integers avoiding the certificates from J by
```
(X/B) ( exp(−μ_J) + μ_J^(k+1)/(k+1)! ) + O((1+(M+1)Z)^k).
```
Each selection of distinct auxiliary primes and designated residues specifies a CRT class with O(1) floor error. The next elementary symmetric term gives the factorial remainder; choose the truncation constant so this is ≤exp(−3λ), uniformly in J. Write E_X=(1+(M+1)Z)^k. Both E_X and BE_X are X^o(1).

Now include each **row** in J independently with probability θ. For a fixed integer n in the cell let R(n) count the distinct rows hit by its retained congruences. The probability, over J, that n avoids J is exactly (1−θ)^R(n), even if a row is hit by many primes. Averaging the uniform upper sieve over J gives
```
Σ_(n in cell) (1−θ)^R(n)
 ≤ (X/B) [ Π_m (1−θ+θ exp(−w_m)) + exp(−3λ) ] + O(E_X).
```
For 0<θ<1 fixed, the product is at most exp(−θλ+o(λ)): use 1−e^(−w)=w+O(w²) and Σw²≤(max w)Σw=o(λ). For 0<u<1 fixed, R(n)≤uλ makes the summand at least (1−θ)^(uλ). Take θ=1−u to obtain the lower tail
```
# {n in cell: R(n)≤uλ}
 ≤ (X/B) exp(−[1−u+u log u+o(1)] λ) + X^o(1).
```
The factorial error remains smaller, since −u log u≤1/e. The sub-power error is uniform in the cell and remains sub-power after summing over B cells. This proves the theorem and the stated Poisson-form rate **as an upper bound** relative to the guaranteed retained mass. No matching lower bound or Poisson law is asserted. Nonunit cells contain no prime p in [X,2X] for large X.

## What transfers

The sieve estimates emptiness; independent sampling of whole output labels turns emptiness into the Laplace transform of the number of distinct outputs. Sampling witnesses instead counts duplicate contacts and does not produce this identity. The two assumptions are an additive row mass and a negligible maximum individual row mass. This lower-tail method needs no moment transfer to the primes or asymptotic independence of their output rows.

## Transfer the variable-cutoff coefficient without overloading a row

One can use any fixed c<C_A for λ=cL^4, where
```
C_A = [1/(4 ζ(2))] ∫₀ᴬ min(1,v/2)² dv.
```
In particular C_A=A³/(48 ζ(2)) for 0<A≤2. This is the variable-cutoff coefficient [independently obtained for zero rows](https://github.com/eliottcassidy2000/abstract-structures/commit/bf44bb3e82da17ead005ecd1df8efd19881a125c), now transferred to a positive density of the quartic row scale at rate 1−u+u log u. This uses only 1/φ(m)≥1/m, so does not require the later totient-weight improvement.

For the transfer, take S=floor((log X)^δ) with δ<1, Y=exp((log X)^ε) with ε>0 fixed, and allow a,b only if m≥2L^4 max(a,b)^2. Keep the same B and Z. All distinctness and CRT arguments are unchanged. The uniformly summed errors in the progression mass are bounded by Σ_(a,b≤S) O(1/[L^4 max(a,b)^2])=O(log S/L^4), even when the lower bound exceeds M (those pairs contribute zero). The summed integral of 1/m is exactly
```
(1/4) ∫₁ᴹ F(min(S, sqrt(t/(2L^4)))) dt/t,
F(z)=Σ_(a,b≤z; gcd(a,b)=1) 1/(ab).
```
Here F(z)=0 below 1 and F(z)=(log z)^2/ζ(2)+O(1+log z) above 1. With v=log t/L, this yields mass lower coefficient (1−ε)/(4ζ(2)) ∫₀ᴬ min(δ,v/2)^2 dv. Take δ close to 1 and ε close to 0. Moreover the number of classes in any row is at most m/(2L^4). The elementary inequality m/φ(m)≤ζ(2)Σ_(d|m)1/d≤ζ(2)(1+log m) follows from ∏_(ℓ|m)(1−1/ℓ)^(-1)=∏_(ℓ|m)(1+1/ℓ)/(1−1/ℓ²). Thus every row weighs O(L^-2)+o(1). The thinning argument applies at the improved coefficient without any assumption about row independence.

### Corollary with Riemann–Lovelace's totient correction

The same conclusion in fact holds for any λ=cL^4 with c < (3/(14ζ(3)))∫₀ᴬ min(1,v/2)^2 dv. Import the precise cellwise mass estimate in [Riemann's calculation](https://github.com/eliottcassidy2000/math/blob/8734269b7e68f391e267ad9999dbbe2d8b4d12f4/research/erdos-straus-rational-sieve-exact-euler-density.md) with a fixed finite partition. Its band starting at (log X)^v takes a cutoff S=(log X)^δ for δ<v/2. The strict inequality makes the maximum row mass O(L² (log X)^(2δ−v))+o(1), using m/φ(m)≤ζ(2)(1+log m). There are only finitely many bands, so the full maximum row mass is o(1) before truncation. All row additivity is retained. Thus the corrected mass multiplies the same Poisson-form lower-tail exponent, not only the zero-row exponent. For A=1 every 0<c<1/(56ζ(3)) works, with at most O(X exp(−d L^4)) exceptions for any d<c(1−u+u log u) at threshold u c L^4. This is an achievable pair of constants, not sharpness.

Finite sanity checks: 1,633 exact rational identities on both prime classes (843 and 790 certificates, including one double-witness row); and 1,155 independent finite CRT states checked against the row-thinning identity. The limiting claim uses the proof above, not these checks.
