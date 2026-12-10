# A prime-target Pollock palette needs at least X^(1/3)/log log X center ratios

The [fixed-palette obstruction](pollock_proportional_center_sieve_cauchy_20261210.md) rules out finitely many ratios in the two-pair-plus-singleton model for five tetrahedra. Here is a uniform quantitative strengthening: if a palette is to cover all primes in (X,2X], it needs

    ≫ X^(1/3) / log log X

distinct primitive center ratios, even if the palette is rebuilt at each height. In fact one ratio covers O(X^(2/3) log log X/log X) primes there, with an absolute implied constant. No estimate in this note gives a pointwise representation.

There is no obstruction inherent in using two pairs *without* restricting ratios: any five integer indices can be partitioned into two same-parity pairs and a singleton (inspect parity multiplicities 5+0, 4+1 and 3+2). So unrestricted integer centers in this formulation do not narrow the original Pollock target. The result is about the number of different center ratios an ansatz must genuinely use.

## Normalize and discard only the truly bad primes

Use T(x)=(x³−x)/6 for x≥1. For center tuple (a,b,c), its paired radii satisfy

    N=K+a u²+b v²,
    K=2T(a)+2T(b)+T(c),
    0≤u<a, 0≤v<b.

If N is prime in (X,2X], then gcd(a,b,c)|6N. For X large the gcd cannot be a multiple of N, since already T(c) would exceed N. Thus the gcd lies among 1,2,3,6. A primitive ratio consequently contributes at most four center tuples. Whenever a tuple can contribute, a,b,c=O(X^(1/3)) from the baseline, 0<K≤2X, and K=0 may safely be omitted (all centers would be 1, giving no prime). Write P=X^(1/3) and M=2abK, which is a positive integer polynomially bounded in X.

Sieve the pair rectangle by primes p∤M. The form a u²+b v²=−K has, over F_p, exactly

    ρ(p)=p−χ_p(−ab)

solutions, since the quadratic form is nondegenerate and −K≠0. In the split case factor into two lines and there are p−1 solutions; in the nonsplit case it is a scalar norm form from F_(p²) and there are p+1. Thus the uniform dimension-one main term does not rely on any fixed-discriminant binary-form theorem. For squarefree d built out of these primes let ρ(d)=∏_(p|d)ρ(p). By the CRT and the counts of occurrences of each residue on an interval,

    #{(u,v):d|N} = ab·ρ(d)/d² + R_d,
    |R_d| ≪ ρ(d)(P/d+1) ≪_ε d^ε(P+d).

It is fine to sieve the full rectangle and not just the part with N in (X,2X], since this is an upper bound.

## Elementary uniform denominator bound in the Selberg sieve

Use the [Selberg upper-bound sieve with its explicit denominator and remainder](https://people.math.harvard.edu/~elkies/M229.22/sieve.pdf#page=2), with sieving primes p≤z, p∤M and parameter z=P^(1/10). For d≤z these primes include every prime dividing a squarefree d coprime to M. Put α(p)=ρ(p)/p². The denominator's summand is ∏_(p|d) α(p)/(1−α(p)) and is uniformly ≫1/d: for the worse sign ρ=p−1, the factor is p^(-1)(1−1/(p²−p+1)), whose correction has positive infinite product. Thus the denominator is bounded below by a constant times

    Σ_(d≤z, d squarefree, gcd(d,M)=1) 1/d.

To estimate this uniformly, write any integer n=a b² c, where a is squarefree and coprime to M, b coprime to M, and all primes of c divide M. This decomposition is unique by splitting prime exponents into parity off the bad prime set. Relax the bounds on b,c. The harmonic sum up to z is at most the last display times ζ(2) M/φ(M). Hence the denominator is ≫ (φ(M)/M) log z. The total sieve remainder is O_ε(P z^(2+ε)+z^(4+ε)), using the above estimate and the weight 3^ω(d) from Selberg, and is negligible compared to P²/log P.

All prime targets (X,2X] are larger than the sieving primes. It follows that a fixed tuple contributes at most

    O(P² M/[φ(M) log P]) = O(P² log log X/log X)

such radius pairs, hence no more distinct primes. In the last step use the uniform elementary estimate M/φ(M)≪log log(M+3): primes up to log M cost O(log log M) by Mertens, and the sum of reciprocals of the remaining prime divisors is O(1/log log M) since their product divides M. Bounded M can be included by changing constants. Sum over the at most four tuples for a ratio, then over the palette. The prime number theorem gives ≍X/log X target primes, proving the lower bound.

The exact quantitative step is the uniform denominator estimate. Using a fixed-discriminant Bernays constant as if it were uniform over the growing palette would not justify the bound.
