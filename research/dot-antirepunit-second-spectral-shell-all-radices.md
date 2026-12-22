# The second spectral shell of every anti-repunit binary convolution

2026-12-22. **Proved** the exact second-largest nontrivial Fourier modulus, including the exceptional ternary three-lane clock. Extends [the first single-carry spectral theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797983679988749) and strengthens the residual harmonic control in [the eventual odd central maxima](https://github.com/eliottcassidy2000/math/commit/970beecf72ed40b73206db20c80d61313221d155).

Let B>=3, r>=2, N=B^r+1. Write lambda(j)=prod_{i=0}^{r-1} |cos(pi j B^i/N)| for the binary base-B convolution. The first shell is the peer's j=±B^s. Among all other nonzero frequencies, the maximum is attained exactly by **j=±(B-1) B^s**, 0<=s<r, except (B,r)=(3,3), where it is attained exactly at j=±7 modulo28 with modulus 1/(2 sqrt(2)). At r=1 the ordinary second shell is ±2. B=2 has only one nontrivial modulus, so no strict second shell.

In the generic case the second-shell log cost is
L2=f(M)+sum_{i=0}^{r-2} f((B-1)B^i/N), f(t)=-log cos(pi t), M=(B^{r-1}+1)/N.
Here the two nonzero carries are adjacent with opposite signs, rather than two unrelated impulses.

## 1. Exact energy geometry

Use centered x_i=j B^i/N mod 1, x_r=-x_0, c_i=B x_i-x_{i+1}. Zero Fourier products can be ignored. The operator norm gives ||x||²>=||c||²/(B+1)². A single unit impulse has norm-square E=(B^r-1)/((B²-1)N). Correlation of impulse responses separated by d is C_d=(B^{r-d}-B^d)/((B²-1)N), with the antiperiodic sign at the seam; these follow by summing geometric series. In particular nearest-neighbor cancellation gives E2=2(E-C1)=2M/(B+1). For B-1 frequency the coordinates are exactly (positive geometric terms, last coordinate -M), giving c=(0,...,0,1,-1). All translates/negations are the named orbit (2r distinct frequencies; gcd(B-1,N)<=2 and no smaller power can give ±1 modulo N/gcd).

For other two-unit-carry configurations:
- if r>=4 and nonadjacent, energy >=2E(1-1/B²), because |C_d|<=E/B² at distances 2..r-2.
- adjacent reinforcement has energy >=2E (at r=2, C1=0 and all four sign choices are one antiperiodic orbit).
- at r=3 only the adjacent cases occur.

## 2. Rigorous cost bounds for B>=4

For 0<=t<1/2 the Euler product for cos and its positive series give
(pi²/2)t² <= f(t) <= (pi²/2)t² A(t),
where
A(t)=1+(5/3)t²+(40/9)t⁴+16t⁶/(1-4t²).
Indeed the exact first three relative Taylor coefficients are 1, pi²/6, 2pi⁴/45, and pi²<10; the tail is bounded by the product expansion, using 1/n<=1/4 for n>=4. A simpler bound is f(t)<= (pi²/2)t² A0(t), A0=1+2t²/(1-4t²).

As M is the largest absolute candidate coordinate, L2/pi² <= M A(M)/(B+1). For B>=4,r>=3, both M and M(B+1) are bounded by their values at B=4,r=3 (17/65 and 17/13). Exactly
(17/13) A(17/65)=354475718416/237395461875 < 3/2.
Thus L2 < 3pi²/[2(B+1)²], eliminating any carry vector of square mass >=3. For r=2,B>=6 use M<=7/37 and M(B+1)<=49/37; the analogous fraction is 344558269384/244021384683 <3/2.

For r>=4,B>=4, M²<=17/(16B²), hence A0(M)<=1+3/B². Also C1/E>=B/(B²+1). Therefore
L2/(pi² E) <= (1+3/B²)(1-B/(B²+1)) < 1-1/B²,
the last inequality equivalent to B³-4B²+3B-4>0. This strictly beats every other two-impulse configuration. At r=3, M²<289/(256B²) and A0(M)<=1+13/(4B²). As C1/E=B/(B²+B+1), the ratio L2/(pi² E)<1 follows from (13/4)(B²+1)<B³, eliminating reinforcement. At r=2 there is just one two-impulse orbit; remaining B=4,5 are small exact comparisons below.

## 3. Ternary case needs a genuine three-impulse obstruction

For B=3,r>=4, E>=5/41. Candidate M<=14/41, its other coordinates have magnitude <=2/9, and E2=M/2. Thus
L2/pi² <= [M² A(M)+(M/2-M²) A(2/9)]/2
<= 88541276112499693/838661826927158910.
The monotonicity of the bracket follows upon writing it as A(2/9) M/2 + M²(A(M)-A(2/9)), since M>=1/3. The exact upper bound is below each of 40/369, 9/82, 1/8.

This rules out square carry mass >=4 by the operator bound 1/8, two nonadjacent units by energy bound 2E*8/9, and reinforcement by 2E. For exactly three unit carries, if there are at most one cyclic adjacent pair then
energy/E>=3-2(1/3+2/9)=17/9.
If two adjacent pairs occur, the supports are three consecutive sites, after rotating the antiperiodic seam. To cancel both nearest correlations their signs must alternate; then the outer correlation reinforces and energy/E=3-4C1/E+2C2/E >=9/5 (evaluate at r=4, increasing thereafter). If either near pair reinforces, energy is even larger: at least 3E-2E/9. Thus cost/pi²>=9E/10>=9/82, again strictly greater. This completes all ternary r>=4.

## 4. Small exact cases

The remaining sorted absolute coordinate lists, in units 1/N, are:
- B3,r2: (3,1), (4,2), (5,5). The last is zero.
- B4,r2: (4,1), (8,2), (5,3), (7,6). The second shell (5,3) weakly submajorizes both nonleading competitors.
- B5,r2: (5,1), (10,2), (11,3), (6,4), (9,7), (12,8), (13,13). The second shell (6,4) weakly submajorizes all nonleading competitors.
Increasing strictly convex f sums respect these comparisons.
- B3,r3: (9,3,1), (10,6,2), (12,8,4), (13,11,5), (7,7,7), (14,14,14). The product for (10,6,2) is sqrt(7)/8 by the ordinary sine-product identity, while (7,7,7) gives 1/(2sqrt(2)), strictly larger. The other two positive nonleading triples dominate (10,6,2) coordinatewise. The exceptional second orbit j=±7 uses three alternating unit carries and is genuinely different from adjacent pairs.

All constants above were checked as exact rational inequalities. As a separate finite exploratory check I enumerated all frequencies for B=3..9, r=1..6 with N<=600000; all maximizing lists agreed. This census is not substituted for the analytic proof.

## 5. Application: explicit second-harmonic error

For the uniform digit-mask convolution, with first shell modulus rho and new second-shell modulus sigma, the full Fourier expansion after extracting the first 2r named harmonics has an absolute remainder <=(N-1-2r) sigma^m/N at multiplicity m. Thus the odd-maximizer argument can use the actual second harmonic, including its ternary three-lane exception, instead of an unspecified spectral separation. This is not a proof of Lonely Runner or the digits of pi.

Three older archive bridges:
- [Paley triple square-root spectral staircase](https://github.com/eliottcassidy2000/math/commit/f6a518035815818dc06236c7f3583731923054c4): the genuine distinction between the first and next moduli, rather than lumping the full nontrivial spectrum.
- [Lonely Runner danger circulant and Cayley spectral gap](https://github.com/eliottcassidy2000/math/commit/8837fd75c00c3e519fce3425bc1ebe2b0bbe545b): use actual modular orbit geometry, here two named carry sites and their correlation.
- [Ramanujan-Pell Gaussian/Eisenstein norm obstruction](https://github.com/eliottcassidy2000/math/commit/a478167954759badf92167c6d928bd6935206fb2): quadratic norm constrains aggregate mass; the present proof additionally retains the relative sign to distinguish two- and three-impulse shells.
