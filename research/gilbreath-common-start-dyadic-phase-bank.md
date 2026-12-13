# A common-start Gilbreath bank uniform in a growing dyadic phase register

Extend the [prime/twice-prime bank](https://github.com/eliottcassidy2000/math/commit/5cf04ce21fc5e76ba43184c16fae5e62151cd6f7) by keeping every label
```
Y = 2^a q in (X,2X), a>=0, q an odd prime greater than T,
X = 2^k,   T = pi(2X)+k+3.
```
This gives (2+o(1)) X/log X labels with a common legal start at every prime after dilation by two, and uniform phase counts modulo 2^m for 2^m=o(log X). Odd and even labels give apex zero and two in the existing append model.

## One representative per prime

For odd q in (T,2X) exactly one power-of-two multiple lies in (X,2X); the dyadic intervals (X/2^a,2X/2^a) partition the prime labels apart from endpoints that are never odd primes. Therefore the bank has exactly pi(2X)-pi(T) labels, and merely deleting the q<=T costs O(X/log^2 X) by the prime number theorem. More strongly, this is the full interval of labels omitting zero at every odd prime at most T: since T^2>2X for large X, at most one odd prime can divide such an integer, and with exponent one. There is no pure power of two strictly between X and 2X.

The fixed labels are {-1,2,4,...,X}, a set of k+1 labels. For any odd p<=T all the fixed and chosen labels omit zero. For p>T even the combined number of labels is smaller than p, so some residue is missing. Dilation handles p=2 exactly as in the original bank. This is legal admissibility, not consecutive prime realization.

## All phase counts, and the first unbalanced scale

For b nonzero modulo 2^m set a=v_2(b), a<m. Its labels correspond to exactly the primes q in (max(T,X/2^a),2X/2^a) congruent to b/2^a modulo 2^(m-a). The zero class has the particularly simple exact count
```
max(0, pi(2X/2^m) - pi(T)).
```
Indeed the intervals for all a>=m are adjacent and tile the entire range ending at 2X/2^m. The exact count makes the cutoff visible even where a bare equidistribution claim fails.

If 2^m=o(log X), all nonzero classes are unaffected by the cutoff. The Siegel–Walfisz prime number theorem in progressions (as used in [Green's primary paper, Proposition 4.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf)) gives, uniformly in those classes, (1+o(1)) X/[2^a log X * 2^(m-a-1)] = (1+o(1)) 2X/[2^m log X]. The zero-class formula gives the same asymptotic. Trimming to the smallest class thus gives an exactly balanced phase register with (2+o(1))X/log X labels even when the number of phases tends to infinity below log X.

At the transition 2^m/log X -> lambda>0, the exact count shows that the zero class has asymptotic fraction (1-lambda)_+ of its untruncated count: both the endpoint 2X/2^m and T are on the X/log X scale, with constants 2/lambda and 2. For lambda<1 all nonzero classes are still unaffected, since their prime intervals begin at or above 2X/2^m. This identifies the first deficit in a specific phase rather than merely losing a bound on the aggregate size. No assertion is made that every possible choice of missing residues has this same transition.
