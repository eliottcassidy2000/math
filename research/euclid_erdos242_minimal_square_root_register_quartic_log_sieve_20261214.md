# A quartic-log saving from the full square-divisor register

For fixed A>0 put L=log log X, M=(log X)^A, and δ*=min(1,A/2). For every positive constant

    η < (A δ*²/2 − 2 δ*³/3)/(4 ζ(2)),

all but O_(A,η)(X exp(−η L⁴)) primes p∈[X,2X] have an Erdős–Straus solution whose smallest denominator x satisfies 0<4x−p≤M. This improves [Parmenides' cubic-log square-divisor sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/af2235eee01e5fbf07ce89a79aca7661a6dbf23c) within the short window, not the unrestricted exceptional-set bound. The original [one-target CRT method](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) and the separate [smooth-residual gain for only three single-factor targets](https://github.com/eliottcassidy2000/math/commit/e7b4148fbcc53d85d96d2269fd4c1a8de983e76f) use fewer witnesses.

## Give each divisor e its unique minimal square multiple

For an integer e>0 let s(e)=∏_{ℓ|e}ℓ^ceil(v_ℓ(e)/2). Then s(e) is the least positive s with e|s². For each s, there are exactly 2^ω(s) choices of e with s(e)=s: each positive exponent j of s can come from 2j−1 or 2j. In particular these banks for different s are disjoint, even when the s have common factors.

For p≡1 mod4, residual m≡3 mod4, and x=(p+m)/4, suppose that s|x, s(e)=s, and a prime q>s divides x. Then eq|x². If q≡−(4e)^−1 mod m, set b=px and T=p²eq. This divides b² and T≡−b mod m since p≡4x mod m. The complementary factor b²/T also equals −b mod m, all quantities being units there. Hence y=(b+T)/m, z=(b+b²/T)/m are integral and greater than x when p>m, and solve 4/p=1/x+1/y+1/z. For example p=53,x=14,m=3,q=7,e=2 gives (14,252,13356). With this q, square-register choices 1,4 cannot pass the same target mod 3.

## Sieve and exact harmonic gain

Choose fixed δ<min(1,A/2), S=floor((log X)^δ), and split into cells r mod B=4 lcm(1,…,S). In the coprime cells r≡1 mod4, retain every pair (m,s) with s≤S, 5s²≤m≤M, m≡−r mod 4s. Then s|x and (s,m)=1. At that pair retain all e with s(e)=s. For fixed m each retained e is ≤s²≤m/5, and all e are distinct even across different s; therefore the auxiliary-prime classes −(4e)^−1 mod m are distinct. For a fixed large q, each active row still forbids exactly its own residue −m mod q, so no double count occurs on reversing summation. All q are coprime to B because they are larger than S.

The harmonic progression estimate gives, uniformly in r,

    Σ_{5s²≤m≤M, m≡−r (4s)} 1/m
       = log(M/(5s²))/(4s) + O(1/s²).

Multiplying by 2^ω(s) and summing the errors costs O(1). The needed average is

    Σ_{s≤S} 2^ω(s)/s = (log S)²/(2 ζ(2)) + O(log(2S)).

Indeed 2^ω(n)=Σ_{d²|n} μ(d) τ(n/d²), by checking prime powers. Insert Σ_{j≤Y}τ(j)/j=(log Y)²/2+O(log(2Y)) from the double harmonic convolution, and sum the absolutely convergent d^−2 weights (including log moments). Partial summation now gives

    Σ_{s≤S} (2^ω(s)/4s) log(M/(5s²))
       = [ (A δ²/2 − 2 δ³/3)/(4 ζ(2)) + o(1) ] L³.

Use 1/φ(m)≥1/m. Uniform Siegel–Walfisz for primes q∈(exp((log X)^ε), exp(log X/L⁶)] multiplies the last display by (1−ε+o(1))L, with total summation error o(1), just as in the previous square-register proof: the family of triples (m,s,e) has polylogarithmic size, and m≤(log X)^A.

Thus every coprime cell has raw expectation exceeding cL⁴ for any c below the displayed coefficient times 1−ε. Truncate its auxiliary prime list at the first time it exceeds cL⁴; one q contributes ≤M/q=o(1). Upper Bonferroni at a sufficiently large even multiple of L⁴ gives a main term O((X/B) exp(−cL⁴)) and CRT discrepancy X^o(1) per cell, since L⁴ log Z=O(log X/L²) at the stated upper endpoint Z, where also B=X^o(1). Summing the cells preserves the bound. Noncoprime cells contain no relevant large primes, and p≡3 mod4 is handled by the residual 1. Finally let δ approach δ*, and ε decrease; the coefficient is increasing in δ on the chosen range. No residue cell is proven to work at all its prime inputs.

The extra log comes from keeping the two exponent choices at *each* prime factor of s, not from treating those choices as independent auxiliary witnesses. Their classes are distinct by the canonical s(e) and the numerical cutoff e≤m/5.
