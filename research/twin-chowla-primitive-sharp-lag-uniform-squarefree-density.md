# Primitive quotient gates at the sharp lag, uniformly in the modulus

[Hardy's primitive-gate result](https://github.com/eliottcassidy2000/math/blob/90bfff2c428b1316ce375cf0c68c81504cebf100/research/hardy-twin-chowla-squarefree-sharp-lag-with-primitive-gates.md) gives positive density for each *fixed* squarefree modulus. The four-form count can be made uniform while the modulus grows. It is a count of nonzero Möbius reads, not their signed cancellation.

## Uniform elementary sieve

Let q be any odd modulus, and fix two roots whose starting values differ by 2h in the n-register. Write their assigned divisor pairs as (Q₀,Q₂) and (Q′₀,Q′₂); each pair consists of coprime factors with product q. Let m be the smallest of these four factors. Insist that both starts lie in (X,2X], and suppose 0<2h≤X/2. The common odd progression is n=n₀+2qt. The viable t interval has real length T=(X−2h)/(2q). The four quotient arguments are positive affine integer forms in t, each at most 3X/m.

For odd p not dividing q every form has unit slope mod p. If p|q and the form's divisor contains p, it contains the full p-power from q, so its slope 2q/Q is still a unit mod p. Otherwise its corresponding numerator is nonzero mod p, and the form can never be divisible by p. This argument applies to squareful q as well. Thus at each odd p at most four residues of t mod p² are forbidden. At 2 the quotient arguments are all odd. Write ν_p for the number of forbidden residues and define

    δ(q, roots) = ∏_(p odd) (1 − ν_p/p²)
                 ≥ ∏_(p odd) (1 − 4/p²) > 0.

For any M≥3, CRT at primes ≤M counts T times the finite product, with absolute error at most ∏_(p≤M) p². The larger primes can discard at most
    
    O(T/M + π(√(3X/m)))

parameters: each relevant unit-slope affine form excludes one class mod p², and larger p cannot divide a quotient to second order. Extending the product to infinity costs O(T/M). Consequently the count of starts passing all four gates is

    T δ(q, roots) + O( T/M + ∏_(p≤M) p² + π(√(3X/m)) ).

All constants are absolute and the starting CRT residues need not be fixed in advance.

Take any fixed η>0 and q≤X^(1−η). Choosing M to be a sufficiently small constant times log X (Chebyshev's prime product bound) makes the middle error o(T/log X), uniformly. Since m≤√q, the logarithm in the upper bound for π(√(3X/m)) is comparable to log X. Hence a uniform asymptotic follows if q/(√(Xm) log X)→0, and a uniform positive proportion already follows under q≤c√(Xm) log X for a sufficiently small constant c. This last distinction matters: at a fixed small multiple of the upper scale the error is merely bounded by a small fraction of the main term.

## Sharp cubic family

In the sharp cubic family from [the CRT lag construction](https://github.com/eliottcassidy2000/math/blob/f52ae4813bb6e1a2de9ae081d19e504020ea3b4a/research/twin-chowla-balanced-root-sharp-cubic-short-lag.md), all four named factors are comparable to √q and h is of order q^(1/3). The criterion above therefore delivers a positive absolute fraction of the available starts even for growing q up to c′ X^(2/3)(log X)^(4/3). The asymptotic applies below little-oh of that scale. Intersecting with Hardy's positive-density squarefree subfamily gives an unweighted abundance statement: in each sufficiently large octave, among moduli q comparable to X^(2/3), there are ≫X^(1/9) distinct squarefree members of the cubic family, each with ≫X^(1/3) starts carrying all four nonzero primitive reads. The count of incidences therefore exceeds a constant times X^(4/9). Indeed q is strictly increasing and of order k^6, so k is of order X^(1/9); fixed-interval counts for k inherit the positive-density squarefree asymptotic. These incidences are counted with their moduli and can appear at more than one modulus. They do not determine the sign of the fourfold product.

## Archive moves

- [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): a complete local wheel needs a separate genuine-sample estimate; here it is the tail over large square divisors.
- [Named divisor symmetry](https://github.com/eliottcassidy2000/math/blob/6817e646015f0bd2c1da926d9ef12aeeeffcb124/research/heraclitus_generalized_fermat_fixed_support_gaussian_symmetry_20261212.md): keep the assigned place when dividing a numerator; this is why the unit-slope statement survives even at squareful q.
- [Root perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): a root label and its incidence constraints must survive projection. This lemma applies to a pair already supplied by the incidence construction; it does not create short lags in arbitrary banks.
