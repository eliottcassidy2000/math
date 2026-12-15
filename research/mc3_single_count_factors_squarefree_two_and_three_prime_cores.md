# One exact MC3 count factors a two- or three-prime squarefree core

**PROVED, binary budget, promised number of prime factors.** The [common-core reduction](https://github.com/eliottcassidy2000/math/blob/f7117c33d4b0270859036a5993062ce1e6c75d1e/research/mc3-composite-common-core-antichain-division-and-factorization-count-gap.md) gives a factoring reduction via a search for the least budget with a second quotient. Here one exact count is enough for a squarefree core with two or three prime factors. The first quotient is still trivial. This is a query bound, not a factoring algorithm without an exact-count oracle.

Let C_d be the simple directed cycle of length d. In C_d × Q = M C_d, a cycle C_a in Q contributes gcd(d,a) copies of C_lcm(d,a). Thus each a must divide d and contributes exactly a copies. Quotients up to isomorphism correspond bijectively to partitions of M using divisors a|d. Write F_d(M) for their number.

## Two primes: one small query

If d=pq for distinct primes, choose M=d−1. Neither the denomination d nor the two extreme multiples past the rectangle can occur. Count (a,b) with p a+q b<=pq−1; the unit-denomination multiplicity is forced. Among the p q pairs 0<=a<q and 0<=b<p, all pairs with a=0 or b=0 fit. The (q−1)(p−1) pairs with both positive split exactly in half under (a,b)→(q−a,p−b), because the weights add to 2pq and cannot equal pq on that interior. Therefore
```
F_d(d−1) = (d+p+q−1)/2.
```
One count gives p+q and hence both roots of the quadratic. This complements the [semiprime floor-sum formula](https://github.com/eliottcassidy2000/math/blob/ac1a72430641ef25b30950fdda4c43b337b92e6e/research/mc3-optional-core-semiprime-floor-sum-and-effective-period-towers.md), which evaluates all budgets given the factors.

## Three primes: extract two moments from one large query

Let d=pqr for three distinct primes. Put K=8 and D=product_(a|d) a=d^4; set S_j=Σ_(a|d) a^j. The generating function is ∏_(a|d)(1−z^a)^(-1). All poles are dth roots of unity, and every pole except 1 has order at most 4 because a nonidentity root requires its order to divide a, excluding at least half the divisors. Restriction to M=dL therefore makes F_d(dL) a polynomial of degree 7, and nonidentity poles can affect only degrees at most 3. This follows from partial fractions: a pole of order ℓ produces a polynomial of degree at most ℓ−1 times the root-of-unity phase. At multiples of d that phase is 1.

At z=1 use z=exp(−t). The first singular terms are
```
1/(D t^K) · [1 + S_1 t/2 + (S_1²/8 − S_2/24)t² + …].
```
For clarity, expand each a t/(1−exp(−a t)) through t² and multiply. The coefficient extraction for the pole at 1 is the residue of exp(Mt) times the displayed singular expression; this is the classical first Sylvester wave (see [Dilcher's polynomial-part formula](https://pmc.ncbi.nlm.nih.gov/articles/PMC7175688/)). Consequently the M^6 coefficient is S_1/(2D·6!) and the M^5 coefficient is (S_1²/8−S_2/24)/(D·5!). On the progression M=dL they are multiplied by d^6 and d^5 respectively, so these two coefficients recover S_1 and S_2 exactly.

To recover the coefficients using one query, define P(L)=7! F_d(dL), which has integer coefficients by forward differences in the basis binom(L,j). Every sample F_d(dj), 0<=j<=7, is at most (7d+1)^8, by counting unrestricted multiplicity vectors in that box. Hence every difference of order j is at most 2^j (7d+1)^8 in absolute value. The absolute coefficients of binom(L,j) sum to at most 1: after multiplying by j!, the sum is the product of (1+i) for 0<=i<j. Thus each ordinary coefficient of P is bounded in absolute value by B=7!·2^8·(7d+1)^8. Query F_d(dL) at L=2B+1 and multiply the output by 7!. Balanced base-L extraction gives the eight signed integer coefficients uniquely by successive reduction and division. The query budget and output length both have O(log d) bits, with absolute constants. This is not interpolation using eight oracle calls: the bound only uses the existence of those hypothetical samples.

Write e_1=p+q+r, e_2=pq+pr+qr and s=S_1−1−d=e_1+e_2. Since S_2=(1+p²)(1+q²)(1+r²), e_1 satisfies
```
S_2 = 1+d²+e_1²+(s−e_1)²−2(s−e_1)−2d e_1.
```
The two roots sum to s+d−1. The actual e_1 is the **smaller** root because e_2+d−1>e_1: already pq>=p+q, pr>=p+r, and qr>=q+r. Recover e_2=s−e_1 and factor T³−e_1T²+e_2T−d over the rationals, e.g. by the standard [Lenstra–Lenstra–Lovász polynomial factorization algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf). All these steps are polynomial in bit length.

Example d=30 gives S_1=72, S_2=1300 and roots 10,61 in the e_1 equation. The smaller root gives e_2=31 and the cubic roots 2,3,5. The wave coefficients were checked by exact partition DP and forward differences at d=6,21,30,70,105,385. The formulas and the one-call guarantee use the two- or three-prime promises, not a general binary-time algorithm for all factored cores or an assumption that factoring is easy.
