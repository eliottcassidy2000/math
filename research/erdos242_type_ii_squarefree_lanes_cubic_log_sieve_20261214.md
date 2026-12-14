# All Type II factor lanes, and a cubic-log saving from a growing bank

For an odd prime p, let κ=d²t with t squarefree, and let M_κ=4dt. In lane κ, factor 4κp+1. Keep exactly the unordered complement pairs R,S with R≡S≡−1 mod M_κ. The disjoint union over κ gives **every Type II decomposition of 4/p, exactly once**, including a possible diagonal factor pair. The squarefree convention gives the weakest sufficient modulus for one fixed multiplier. It extends the [aligned divisor graph](https://github.com/eliottcassidy2000/each-problem/blob/05d24a98dd6a57f71a52708015efc2775a382fa0/erdos-242/aligned-type-ii-factor-lanes-sieve-and-dickson-blind-core.md), rather than adding duplicate tests for the same multiplier.

The prime-probe budget of the first K lanes satisfies
[
\sum_{\kappa\le K}\frac{1}{\varphi(M_\kappa)}
  = \frac{9}{8\pi^2}(\log K)^2+O(\log K).
]
As a consequence, the number of primes p≤X missed by this **particular** bank of full Type II lanes with κ≤(log X)^(2/3) is at most
[
X\exp\left[-\left(\frac{1}{6\pi^2}-o(1)\right)(\log\log X)^3\right].
]
This is a bound for failures of a specified short bank, not a new record for all Erdős–Straus exceptions, nor a proof there are none. The fixed-bank obstruction under Dickson still holds for the full, nonaligned lanes.

## Exact squarefree normalization

Write the ordered Type II denominators as x,pY,pZ, with Y≤Z and p not dividing x. Set g=gcd(Y,Z), A=Y/g, B=Z/g. The equation gives

    (4x−p)/x = (A+B)/(gAB).

The first fraction is reduced; gcd(A+B,AB)=1. Put c=gcd(A+B,g), t_0=g/c. Then

    x=t_0 AB,   p=4t_0 AB−(A+B)/c,
    (x,pY,pZ)=(t_0 AB, p c t_0 A, p c t_0 B).

These are the usual Type II coordinates in [Elsholtz–Tao, equations (2.13)–(2.21)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A1AB4837F744ED30E0F1243E65C2B646/S1446788712000468a.pdf/counting_the_number_of_solutions_to_the_erdosstraus_equation_on_unit_fractions.pdf#page=14). The invariant multiplier in their factorization is κ=c²t_0. Taking R=4ct_0 A−1 and S=4ct_0 B−1 gives RS=4κp+1. Since c divides the largest square divisor's square root d, the canonical modulus M_κ=4κ/d divides 4ct_0.

Conversely set A'=(R+1)/M_κ, B'=(S+1)/M_κ and return (t A'B', p d t A', p d t B'). Multiplication of the two factors shows d p=4dt A'B'−A'−B', so the reciprocal identity holds. Also p≥4t A'B'−A'−B'≥2t A'B'; each of t,A',B' is <p. Thus p does not divide the first denominator. If h=gcd(A',B'), the relation forces h|dp, and since h<p and p is prime, h|d. Normalizing to coprime A'/h,B'/h replaces d,t by d/h,th², and preserves both κ and R,S, with gcd of the reduced sum and new g equal to d/h. Hence taking the squarefree convention is an exact inverse, not a many-to-one relaxation. A diagonal factor pair can occur: p=7, κ=8, R=S=15 gives (2,28,28).

For a finite completeness bound put u=floor(p/4)+1. Since c=(A+B)/(4x−p), one has

    κ=t_0 c² ≤ ((x+1)/(4x−p))² ≤ ((u+1)/(4u−p))².

Here t_0(A+B)²≤t_0(AB+1)²≤(x+1)²; the last ratio decreases in x. This also supplies an independent finite-test cutoff. A replay enumerated 1,992 Type II decompositions at the 167 odd primes through 997, agreeing exactly with direct factorization of ( (4x−p)Y−x )((4x−p)Z−x)=x². At p=2521 there are three, with κ=9,11,98. The κ=9 lane already sees 47·1931=4·9·2521+1, both −1 mod 12, yielding (644,30252,1217643). In particular a prime probe in an unaligned lane sees this example before the first aligned hit at 11.

## The squarefree lane budget

The Dirichlet series in κ of 1/φ(4dt) factors as (1/2)ζ(1+s)ζ(1+2s)J(s). To check this let x_ℓ=ℓ^(−1−2s), y_ℓ=ℓ^(−1−s), and c_ℓ=(1−1/ℓ)^−1 for odd ℓ. After removing the two zeta factors, the local factor of J is 1−y₂² at 2, and at odd ℓ it is

    (1−y_ℓ)(1+(c_ℓ−1)x_ℓ+c_ℓ y_ℓ).

The coefficient series of J converges absolutely in a neighborhood of s=0; its first nonconstant terms there are O(ℓ^(−2+4ε)) in absolute Dirichlet norm. At zero the odd factors are 1+ℓ^−2. Thus J(0)=(3/4)∏_(ℓ odd)(1+ℓ^−2)=9/π². The base convolution sum of 1/(du) over d²u≤K is (1/4)(log K)²+O(log K), by harmonic summation. Convolving with J changes only the leading multiplier and the O(log K) error, since its coefficients have absolutely finite log moments. This proves the displayed budget.

## A slowly growing bank: elementary, uniform truncation

Write v=log log X and fix 0<η<1. Take K=floor((log X)^η), z=exp(log X/(Kv³)), and z₀=exp((4K)^(1/B)) with B>η/(1−η) fixed. For auxiliary primes ℓ in (z₀,z], lane κ supplies a forbidden input residue p≡−(4κ)^−1 mod ℓ whenever ℓ≡−1 mod M_κ. The moduli M_κ are at most 4K. These residues are distinct at an auxiliary prime because ℓ>4K. Let ρ(ℓ) count them and T=Σ ρ(ℓ)/ℓ.

[Siegel–Walfisz in log-power moduli](https://math.colgate.edu/~integers/y65/y65.pdf#page=3), followed by partial summation for each M_κ, gives uniformly
     
    T = (log log z−log log z₀) Σ_(κ≤K) 1/φ(M_κ) + o(1).
     
Indeed the summed exponential remainder from z₀ onward is negligible even after multiplying by K. Therefore
     
    T = [9/(8π²) · η²(1−η−η/B)+o(1)] v³.

An even Bonferroni truncation at s=O(Kv), chosen sufficiently large compared with T and even, gives an upper bound for all integers ≤X avoiding the residues. By CRT each term's main part is X times the product of ρ(ℓ)/ℓ; total rounding error is at most (1+(K+1)z)^(s+1)=X^o(1). The difference between the truncated main sum and the full product is at most Σ_(j>s)T^j/j!≤e^(−2T) when s≥20(T+1). The product itself is at most e^−T. Thus the miss count is at most 2Xe^−T+X^o(1). This argument needs no distribution statement for large products of auxiliary primes. Take η=2/3 and then B arbitrarily large to obtain the stated coefficient 1/(6π²). It concerns only this explicit bank; the fully unrestricted [Vaughan exception bound](https://doi.org/10.1112/S0025579300002886) is much stronger.

## Why fixing the bank still does not close the problem

Assume Dickson and fix any finite κ bank. As in the aligned proof, restrict p to 1 mod a sufficiently divisible fixed modulus, so the exact frozen factor C_κ of 4κp+1 divides 4κ+1 and the complementary linear forms are admissible and can simultaneously be prime. A factor pair then has an endpoint dividing C_κ. If a divisor R of 4κ+1 were −1 modulo M_κ, its complement in 4κ+1 would also be −1. But (M_κ−1)^2>4κ+1 for κ=d²t with t≥1. Thus even the full complement graphs all fail along these conditional examples. The p≡1 mod840 and prime companion restrictions in the aligned construction can be retained without change.

The [divisor-symmetry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) is the structural template: removing the square redundancy changes which residues can see a whole family, while each surviving complement edge still reconstructs its marked denominators. The new gain is an arithmetic budget, not a covering theorem for every prime.
