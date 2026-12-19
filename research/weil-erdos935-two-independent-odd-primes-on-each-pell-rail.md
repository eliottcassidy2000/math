# Two separate moving primes on both Pell rails for Erdős 935

Fix η>0. Let n,n+1,n+2 have a square center and one endpoint twice a square (either Pell rail). Suppose B₂(n(n+1)(n+2))≥η n(n+1)(n+2). For all sufficiently large such n, the other endpoint must contain **two distinct odd primes of odd exponent at least three**, each ≫log log n. Moreover the primes lie in different adjacent Pell factors of that endpoint. This is more restrictive than knowing the squarefree kernel of the triple has two primes: each witness is at least cubic and escapes on its own.

## One bound for every Pell factor

Put (1+√2)^s=Q_s+P_s√2 with P_s the ordinary Pell numbers. If P_s=c z² for c positive squarefree, then Q_s²=2c²z⁴+(−1)^s. Set X=2c²z² and Y=2c²zQ_s. Thus
```
Y² = X³ + (−1)^s (2c²) X,
X = 2c P_s.
```
The cubic has nonzero discriminant. The [classical Baker integral-height bound, reproduced in Bugeaud's paper](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/84B32F1FA37B88E2286946B9C27C7895/S000497270001460Xa.pdf/div-class-title-on-the-magnitude-of-integer-points-on-elliptic-curves-div.pdf#page=1) gives log X ≪ c^(2A) for an effective absolute A>0. Consequently c≫(log P_s)^(1/(2A)), with an effective absolute implied constant. This prices moving squareclasses in one factor separately, not just the discriminant of the triple.

## Apply to the two adjacent factors

For n=2P_t² and n+1=Q_t² (forward), t is even and n+2=2P_(t−1)P_(t+1). These two factors are odd and coprime. For n+2=2P_t² and n+1=Q_t² (reverse), t is odd and n=2P_(t−1)P_(t+1); the two factors have gcd 2, so their odd parts are disjoint. These are the [marked Cassini factorizations](https://github.com/eliottcassidy2000/math/blob/eed05b9164b5d73a7960aaf5404d5dbe55cf0a2b/research/weil-erdos935-complete-single-prime-twist-classification.md). In both cases P_(t±1) are each comparable to √n for large n, by the Pell recurrence or its root formula. Every odd prime of either factor has the same valuation in the triple product, because it cannot occur in the other Pell factor or the other two sites. In particular, the product of the exponent-one odd primes in either factor is at most η^(-1), since B₂ discards exactly those primes.

For each Pell factor, write its squareclass c as the product of its possible 2 factor, the odd primes of exponent one, and the product T of odd primes with odd exponent at least three. The first two parts together are ≤2η^(-1). It follows that
```
T ≥ c_0 η (log n)^(1/(2A))
```
for each factor, with absolute effective c_0>0. Chebyshev's primorial bound then gives a prime of this type of size ≥ c_1 log log n−O_η(1) in each factor. Their odd coprimality makes the two primes distinct. The product of all such primes from the two factors is at least c_0² η² (log n)^(1/A).

The difference from [the earlier whole-triple height argument](https://github.com/eliottcassidy2000/math/blob/e0a74e9f713327f2bdd29e5b8eaf476059e9ca73/research/weil-erdos-367-935-sharp-block-collision-factor.md) and its [disjoint-triple extension](https://github.com/eliottcassidy2000/math/blob/d95d2e35e527dd5048f90f1399f50a01c0dbe14b/research/erdos-935-disjoint-triple-logarithmic-odd-cube-fence.md) is that this obtains two separate witnesses **inside one endpoint**. It uses the older marked lattice discipline (convert to a cubic without identifying the two factor coordinates), the named-return versus valuation distinction (a prime address in one factor does not migrate to the other), and the disjoint-prime overlap rule. The cubic substitution was checked by exact integer arithmetic for the first 25 positive Pell indices. It does not prove that these witnesses cannot exist, or treat arbitrary starts off the two rails.
