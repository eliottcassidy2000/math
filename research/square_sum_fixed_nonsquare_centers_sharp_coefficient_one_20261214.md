# Every fixed nonsquare center has sharp leading coefficient one

**Theorem.** Fix a positive integer C for which D=2C is not a square. The square-sum graph has an infinite independent set of admissible ports a²−C whose roots a have natural density 1. If H_C(r) denotes the minimum maximum vertex label of an induced r-arm subdivided star with the center forced to be C, then

    H_C(r) = (1+o(1)) r².

In particular this gives the exact leading coefficient at centers 3, 5, 23 and 287. The coefficient-one statement is for nonsquare D, not square D and not a bound uniform in C. Subleading height losses are possible. The proof upgrades the [finite split-prime incidence argument](https://github.com/eliottcassidy2000/math/blob/795c4c93d90d9c87eae80660b960af36eafadbab/research/square_sum_center23_beats_every_periodic_bank_20261214.md) and uses [Hooley's normalized-root equidistribution theorem](https://doi.org/10.1112/S0025579300003466).

## 1. A first moment in a fixed marked class at the critical scale

Let F(a)=a²−D. Fix constants 0<α<β and count its positive divisors in (αX,βX] for a≤X. We will prove that only o(X) arguments a have any such divisor. This is a qualitative endpoint bound, **not** the order of magnitude conjectured by [Ford–Qian](https://arxiv.org/pdf/1910.02832#page=3).

Let S be a finite set of odd primes p not dividing 2D at which F has two roots, and fix an integer K≥1. Put q=∏_(p∈S) p^K. Consider a class a≡r mod q in which every v_p=v_p(F(r)) is strictly below K. Then the valuations are fixed in the class. Put T=∏_(p∈S)p^v_p and G_r(w)=F(qw+r)/T. This polynomial is integral, irreducible over Q, and primitive: its leading coefficient has prime support only in S, while its constant coefficient is a unit at each of those primes. For n coprime to q the number of roots of G_r modulo n equals ρ_F(n), by the invertible affine substitution. There are no roots if n is divisible by a prime in S.

We use ∑_(n≤Y)ρ_F(n)∼λ_F Y with λ_F>0. Indeed the Dirichlet series is ζ(s)L(s,χ)/ζ(2s) times finitely many bad-prime corrections, where χ is the quadratic character of the field Q(√D). At a good split p the local factor at s=1 is E_p=(p+1)/(p−1), and at a good inert p it is 1. At a bad prime the prime-power root counts are bounded (solve first for the valuation of the root, then for a unit square), so the correcting series are absolutely convergent at 1. The hyperbola estimate for 1*χ and absolutely summable convolution establish the asymptotic, including after removal of the finite set S. Thus G_r has mean root count λ_S=λ_F/∏_(p∈S)E_p.

Write a divisor of F(a) uniquely as d=c n with c|T and (n,q)=1. For fixed c, count w with 0<qw+r≤X, w mod n a root of G_r and αX/c<n≤βX/c. Hooley's theorem and the mean root count imply that (n/X, (w mod n)/n), counted over root residues and divided by X, has limiting measure λ_S ds du on fixed bounded rectangles. This follows by subtracting the theorem's prefix counts at the two n endpoints. For each s=n/X, the integer translates of u=w/n mod 1 making 0<qw+r≤X have total integrated multiplicity 1/(qs) in u∈[0,1). Since s≥α/c, there are finitely many translates with piecewise-continuous interval boundaries, and rectangle approximation applies. The number of pairs from this c is therefore asymptotic to (λ_S X/q)log(β/α), independent of c. Consequently the conditional mean number of divisors per a in the class tends to

    A ∏_(p∈S) (1+v_p)/E_p,    A=λ_F log(β/α).

This is a weighted statement about (argument, divisor) incidences. It does not imply that a positive proportion of arguments have a divisor.

## 2. The fractional moment loses mass at every split prime

Under uniform residues at split p, the valuation V_p has Pr(V_p≥k)=2/p^k for k≥1, by Hensel. The variables at distinct p are independent by CRT. The omitted classes with any valuation ≥K have total density at most ∑_(p∈S)2/p^K. In the other classes Markov bounds the hit fraction by the lesser of 1 and its conditional mean. Sending X→∞ with S,K fixed and then K→∞ therefore bounds the total upper hit density by

    E min(1,A ∏_(p∈S) (1+V_p)/E_p)
      ≤ √A ∏_(p∈S) E sqrt((1+V_p)/E_p).

For large split p, Pr(V_p=0)=1−2/p, Pr(V_p=1)=2/p+O(p⁻²), and the contribution to E sqrt(1+V_p) from larger valuations is O(p⁻²). Taking the square-root normalization explicitly gives

    E sqrt((1+V_p)/E_p) = 1 − (3−2√2)/p + O(p⁻²).

The reciprocal sum over split primes diverges (for instance from the prime number theorem in fixed progressions), so these finite products tend to zero. The order of limits matters: every use of Hooley is for a fixed polynomial, so **no uniformity in the marked modulus is assumed**. The upper hit density is zero. Equivalently, a linear first moment for divisor incidences can be carried by a vanishing fraction of arguments; averaging the conditional incidence mean before clipping at 1 would miss this.


### The optimal tilt of this detector is Ford's exponent

For any fixed 0<t<1 the same clipping bound uses min(1,z)≤z^t. At split p,
```
E[((1+V_p)/E_p)^t] = 1 − 2(1+t−2^t)/p + O_t(p^-2).
```
Taking all suitable split primes through Z, the fixed-field split-prime Mertens estimate gives a product of order (log Z)^−(1+t−2^t). The strongest exponent of this detector occurs at t*=−log(log 2)/log 2, where 2^t*=1/log 2. The exponent is
```
δ = 1 − (1+log log 2)/log 2.
```
This is the same constant that occurs in [Ford's integer divisor-interval theorem](https://annals.math.princeton.edu/2008/168-2/p01), here appearing as a fractional-moment distinction between argument density and incidence mass. In this proof Z is the **marked-prime cutoff**. It is not the physical X cutoff: for each Z, X goes to infinity first. The coincidence does not establish an error of order (log X)^−δ or the Ford–Qian critical-scale conjecture.

## 3. Natural density one and the leading star height

Remove each root a that has a distinct positive partner b<a at a square contact, and also the finitely many roots that fail the basic port-label conditions or have a²≤D. This is an independent set: in each conflict the larger root was removed. For a∈(X/2,X] and b<a, the factorization

    (z−b)(z+b)=a²−D,    z²=a²+b²−D

makes d=z−b a divisor with d≤a≤X and d≥c_0 X, for some fixed absolute c_0>0 and all sufficiently large X (use z+b≤(√2+1)X and a²−D≥X²/5). The preceding result says that o(X) roots are removed in that band. Summing over dyadic bands, including the whole overlapping top band when the cutoff is not dyadic, proves that the removed roots have natural density zero. This fixes a single infinite bank and is stronger than a limsup-only construction. For example, the [infinite private-leaf construction](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md) can then retain natural density 1 of its ordered port roots, without a leaf-height assertion for that infinite star.

For finite height, use the [arbitrary port bank to private leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md): an independent bank through M loses only o(M) roots when one attaches private leaves with all labels ≤M²−C. Hence for every fixed ε>0 the cutoff M=ceil((1+ε)r) gives at least r arms for large r. Conversely r distinct positive port roots force M≥r, so H_C(r)≥r²−C. Let ε→0.

## Scope checks

- If D is square, F is reducible; the Euler mean and split-product argument do not apply. Actual affine matchings are known there.
- No rate for the o(M) exceptional count is asserted here. The proof is consistent with linear edge counts, secondary lower bounds, and abundant actual edges inside specified periodic classes. In particular it does not claim the critical interval is usually empty with the conjectured Ford–Qian rate.
- For a fixed η>0 the same proof removes only o(M) roots a∈(ηM,M] that have **any** partner b≤M. The density-one infinite bank uses the larger-endpoint rule instead of removing every root incident to some arbitrarily distant partner.
