# The free-center square-sum star reaches its sharp constant at a quantitative rate

Let H_free(r) be the minimum largest label of an induced square-sum subdivided r-star when the positive center label may vary. Then
```
r² − O(r) ≤ H_free(r) ≤ r² + O(r²/log log r).
```
This strengthens [Littlewood’s sharp leading coefficient](https://github.com/eliottcassidy2000/math/commit/df1ce84961d2e01b9056bb59086d180a323cc1d3). The key change is to count conflicts in their *physical thin shell* before averaging over centers. The shell width cancels the cost of forcing the center into a short interval. The weighted private-gap sieve then loses less than the center step.

## Count the thin shell before dividing by the number of centers

Use large M, ε=1/log log M, and δ=ε²/4. Permit roots t in [εM,M], centers C in [1,δM²], and ports t²−C. Pick a guard prime P between 4/ε and 9/ε. Choose all odd local primes up to y=c log M for a fixed sufficiently small positive c, so their product L is at most M^(1/10) by Chebyshev’s bound. For large M the guard P is among them. Impose one fixed nonsquare value for 2C at each of these primes. Write
```
J = ∏_(3≤ℓ≤y, ℓ prime) (1−1/ℓ) ≪ 1/log log M.
```
There are asymptotically δM²/L eligible centers. At an odd local prime ℓ, the conflict equation a²+b²−z²=2C has exactly ℓ(ℓ−1) solutions (a,b,z), since (b−z)(b+z)=2C−a² has a nonzero right side for every a. Thus L²J residue triples mod L pass the tests.

Now group root pairs by dyadic shells A/2<max(a,b)≤A, with A≤M and A≥εM up to an endpoint shell. In each shell and for each permitted pair (a,b), the actual conflict root z must lie in the interval
```
sqrt(a²+b²−2δM²) ≤ z < sqrt(a²+b²).
```
This interval has length O(δM²/A): its lower endpoint is at least a constant times A, since both roots exceed εM and 2δ≤ε²/2. Fix a permitted residue triple. There are O(A²/L²) physical choices of a,b, and for each, O(δM²/(AL)+1) choices of z in the indicated residue. Summing over the L²J permitted triples and over shells bounds the number of physical conflicts for all possible centers by
```
O(J (δ M³/L + M²)).
```
A triple fixes its own center, so averaging produces a center with O(J(M+L/δ)) conflicting pairs. Here L/δ=o(M). Delete one endpoint per conflict. Excluding multiples of P and discarding the bottom εM roots each cost O(M/log log M) more. This yields an independent port bank of size M−O(M/log log M). In contrast, counting conflicts in the entire box before averaging introduces an unnecessary factor 1/δ.

## Add leaves without spending that accuracy

For each surviving root t, choose q prime in [Q,2Q], h=Pq, and leaf C+h(2t+h). Take z₀=ceil(12 log log M)>P, Q=exp(log M/(100 c₀ log log M)) for a sufficiently large fixed c₀, and roughness cutoff Z=ceil(4PQ/ε). Require 2t+h to have no prime factor at most Z.

The [weighted square-sum gap-moment proof](https://github.com/eliottcassidy2000/math/commit/82e3b218a6feff3e418576ac9ed0b890e9a316f4) transfers directly with q replaced by Pq in the affine expression. For ℓ>z₀, multiplication by P is a unit; the forbidden class is zero exactly at t=0 mod ℓ and otherwise one unit gap. The exact positive damping and the two-gap unit average are unchanged. For ℓ≤z₀ choose a reduced class of q by CRT for each t class; at P the condition is automatic after deleting its multiples, and at 2 the expression is odd. The pre-sieve modulus is at most a fixed power of log M, so all the Siegel–Walfisz estimates in the weighted proof are still uniform; the physical truncation error acquires only that polylogarithmic factor in its power-saving remainder. Also log Z is asymptotic to log Q, so the truncation levels and the outer factor bounds are unchanged. Taking a fixed logarithmic failure bound O(1/log M) suffices here. Apply this estimate to all eligible physical roots before restricting to the surviving independent set; no randomness or equidistribution of that set is assumed.

The exact contact argument remains Littlewood’s. If a port v meets the new leaf at square root v+g, then g(2v+g)=h(2t+h), so g≤2h/ε≤Z. Roughness makes g divide Pq. If g is proper then h/g≥min(P,q)>2/ε, forcing v>M, impossible. Thus g=h and v=t. Modulo P, all center–leaf and leaf–leaf sums equal the imposed nonsquare 2C, and a port cannot equal a leaf or the center. The maximum leaf height C+O(PMQ+P²Q²) is below M² for large M, and every port also lies below M². Distinct leaves follow from the unique contact.

There are at least M−O(M/log log M) complete arms at height M². Taking M=r+O(r/log log r), then discarding excess entire arms, proves the upper bound. Conversely positive port labels below height H have distinct roots in (sqrt(C),sqrt(C+H)], whose length is at most sqrt(H). This gives H≥(r−1)².

The new reusable operation is shell-first averaging: keep the output coordinate range imposed by the parameter one is about to average over, rather than counting every compatible residue in a full box.
