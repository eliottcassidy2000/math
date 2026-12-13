# Erdős–Straus: a forest of primitive partners and a stacked residue-graph sieve

Two exact graph views for primes p, with a local expansion theorem and an exceptional-set estimate. This is not a pointwise proof of the conjecture. See [Elsholtz–Tao](https://terrytao.wordpress.com/wp-content/uploads/2011/07/egyptian-count13.pdf) for standard Type I/II terminology and the established context, and [Bradford](https://arxiv.org/abs/2403.16047) for denominator factor tests.

## 1. Each primitive Type II layer is a forest

Write a Type II solution as (c,pA,pB), p∤c. Put A=g u, B=g v, gcd(u,v)=1. The reciprocal equation gives
    c = p g u v / (4g u v−u−v).
Set h=gcd(g,u+v), g=ht and u+v=hs. Then c=p t u v/(4tuv−s). The positive denominator is coprime to t and to uv: gcd(t,s)=1, while s, as a quotient of u+v, is coprime to uv. It therefore equals p (the alternative 1 contradicts p∤c). Conversely any coprime u,v with positive 4tuv−p dividing u+v yields
    h=(u+v)/(4tuv−p),   (c,pA,pB)=(tuv,phtu,phtv).
Here p∤tuv: if p divides u or v then it cannot divide (u+v)/h, and if p divides t then 4tuv−p≥3p u v>u+v. This gives precisely the Type II solutions, including the diagonal if applicable. Also p/4<c≤(p+1)/3, since u+v≤uv+1≤c+1. For a given coprime pair u,v the only possible t is floor(p/(4uv))+1, because 1≤4tuv−p≤u+v<4uv.

For fixed p,t, make the coprime u,v that satisfy the divisibility test adjacent, ignoring the possible diagonal u=v=1. At vertex u, any partner v must first pass the strip test
    (4tu−1)v−u ≤ p ≤ 4tu·v−1.
For consecutive v and v+1, the lower endpoint of the second minus the upper endpoint of the first equals 4tu−u−v. The strips indexed by 1≤v≤(4t−1)u are therefore disjoint. Each vertex has at most one smaller neighbor, hence every layer is a forest (the largest vertex of a cycle would have two smaller neighbors). The balanced edges max(u,v)≤(4t−1)min(u,v) are a matching. All other outward edges multiply the vertex label by more than 4t−1. Thus one can search a deterministic balanced partner or branch out at a strictly larger multiplicative scale. This does not force the forest to have an edge. An independent exact replay for all 238 odd primes through 1500 matched these edge labels against the rational-residual search, totaling 3304 Type II witnesses up to exchange of A and B.

## 2. Fill both target residues with one divisor-ratio chart

Take p≡1 mod 4 prime and a fixed prime q≡3 mod 4. Put x=(p+q)/4. Both p and q are coprime to x. On the unit group modulo q, form a product graph whose step for a prime power r^e exactly dividing x chooses an exponent t∈[−e,e]. Its reachable residues are d=a/x mod q, a∣x². The targets are −1 for Type II and −p for Type I. Indeed with b=x²/a for Type II, the two extra denominators are p(a+x)/q and p(b+x)/q. With b=px²/a for Type I, the two extra denominators are (a+px)/q and p(b+x)/q. In each case the first congruence forces the complementary one because ab is already prescribed.

Let S contain the distinct unit classes of prime divisors of x. If |S|>(q−1)/2 then for every unit z there are classes r,s∈S with r/s=z, by intersection of S and zS. For z≠1 these are distinct, and using one +1 and one −1 step gives the required reachable unit. Thus both types exist at this same x. This ratio argument does not require q to be safe.

At q=11 one can do better using the product C₂×C₅ (quadratic sign and cyclic coordinate). If S has at least five classes and includes a nonsquare, both sign layers fill. Two nontrivial square classes each give a three-point symmetric progression in C₅, which sum to C₅ by Cauchy–Davenport; a nonsquare transfers to the other layer. Otherwise at least three classes are nonsquares. If −1 is present, it independently changes the sign, and the other two nonsquares have nonzero logarithms, so their three-point projections fill C₅. If −1 is absent, three of the four nonzero logarithms contain an opposite pair a,−a and a class ±2a. At even parity the first pair gives 0,±2a and pairing with the third gives ±a. At odd parity the single steps give all nonzero values and the three steps give zero. In contrast all-square support cannot hit either target at q=11, since p≡4x mod 11 is then a square. For an explicit example p=2408689, q=11 and x=602175 have both types; the Type I first factor a=105 and Type II factor a=9 meet the two congruences.

## 3. Stack failures, not successes

For any fixed finite list Q of distinct primes q≡3 mod 4, the number of primes p≤X with p≡1 mod 4 for which **none** of those shifts is certified by the half-group ratio test is
    O_Q(X/(log X)^(1+|Q|/2)).
In particular for each fixed A there is a finite list of offsets such that both types occur at the same first denominator (p+q)/4 for all but O_A(X/(log X)^A) primes in this class. This is a restricted location theorem, not a claim to improve the best unrestricted exceptional-set estimates or to settle every p.

For a failed shift q at least half the unit classes of factor primes of x are omitted. Fix one omitted half E_q for every q, then take a finite union over those choices. Let ℓ be a sifting prime, excluding finitely many primes dividing 2, a q, a q−q′, or at most |Q|+1. The forbidden p classes mod ℓ are 0 (since p is prime, after excluding the O(z) primes p≤z) and −q for each q for which ℓ mod q belongs to E_q. These classes are distinct; for each q the latter prevents ℓ dividing (p+q)/4. If g(ℓ) denotes the number of forbidden classes, Mertens' theorem in fixed arithmetic progressions gives
    Σ_{ℓ≤z} g(ℓ)/ℓ = (1+|Q|/2) log log z + O_Q(1).
Use the standard fixed-dimension upper-bound sieve with z=X^δ for a sufficiently small fixed δ, so the exact CRT remainder O(∏_{ℓ|d}g(ℓ)) summed at the sieve level is smaller than the main bound. The resulting bound is the displayed one, by the local-density product. See [Selberg upper-bound sieve, Theorem 21.1](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf#page=257). The important quantifier is the intersection of failures across shifts: a union of separate exceptional-set bounds would not add the savings.

Local q=11 expansion and fixed-shift sieve developed with the independent Erdős–Straus research pass; the strip forest and stacked ratio test are complementary arguments.
