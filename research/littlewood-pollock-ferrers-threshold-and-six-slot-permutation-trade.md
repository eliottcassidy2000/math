# Signed Ferrers banks separate all matching trades; higher CRT banks need not

**Exact local statements, not an integer-height bound for Pollock.** The [two-prime signed Ferrers classification](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) has a linear separation interpretation. In ten CRT factors, a half-bank passes the four-slot zero test but fails the analogous six-slot test, across the *entire unit core*, not just a single sign cube.

## One formal coordinate per prime and magnitude

For each local opposite pair choose a reference representative a and send residue ±a to ±e_{i,a} in its factor block; send zero to zero. Concatenate all blocks to obtain v(x). A tuple sums to zero in this formal lattice exactly when it balances every local magnitude separately. This gives zero for both the index sum and the depressed cubic sum, since every ± pair cancels. For **four** slots it is also necessary in characteristic >3: at sum zero, the sum of cubes is −3(x₁+x₂)(x₁+x₃)(x₁+x₄); after choosing the first opposite pair the second is forced. Necessity at larger tuple sizes is not asserted.

The bank has no balanced tuple of *any* length iff its signed formal vectors lie in an open linear half-space through the origin. Indeed, such a functional forbids a zero sum. Conversely, if no functional is strictly positive on the finite bank, zero lies in its convex hull. Rational linear constraints admit a rational convex witness, so clearing denominators gives a balanced multiset. For periodic banks the copies can be taken at distinct positive indices. On a single sign cube this is the self-dual form of Chow–Elgot asummability; see the discussion in [Lozin et al.](https://proceedings.mlr.press/v76/lozin17a/lozin17a.pdf).

For two factors, assign each vertex magnitude a weight signed by its chosen sign. Make absolute weights decrease strictly from source to sink of the Ferrers orientation; use any order within a layer. A nonzero residue pair always has the sign of its owner on the larger term, hence has strictly positive score regardless of the other sign. The same weight also works on the zero axes when their signs are assigned consistently. Thus **every extremal two-factor four-slot avoider also excludes every all-length magnitude-balanced trade**. This does not forbid every six-term modular zero from other mechanisms.

## Ten factors: a first trade with six slots

View nine Boolean entries as a 3×3 matrix X. Let L(X) encode its three row sums followed by its three column sums as six base-4 digits. Write b=(111111)₄. Class X positive if L(X)>b, negative if L(X)<b; at equality class the even permutation matrices positive and the odd ones negative. The digited sum is linear in X, and at equality the Boolean matrices are exactly the six permutation matrices. In ten sign coordinates choose, from each antipodal pair, the vector (1,2X−1) when X is positive and its negative when X is negative.

A balanced four-tuple would have two representatives with first coordinate +1 and two with −1, hence X₊+Y₊=X₋+Y₋. Applying L shows all four must be on the equality slice. But two distinct even permutations of three letters differ by a 3-cycle, so the union of their matching edges is a single alternating hexagon. Its only decomposition into two perfect matchings is that original pair. A repeated permutation also has unique decomposition. Thus no sum of two even permutation matrices equals a sum of two odd ones.

For six slots, the three even permutations and three odd ones each sum to the all-ones matrix J₃. Their signed representatives therefore form a balanced sextet. In matching language, a pair switch on the hexagon cannot exchange the decompositions; three matchings can exchange them in K₃,₃. This is a combinatorial analogy with [matching-strip trades and Petersen recognition](https://github.com/eliottcassidy2000/math/blob/77bd0a57b450b950b1d88f2fcff0908f847a4b96/05-knowledge/results/moore_square_trades_20261129/ENDPOINT.md), not a transfer of the Moore endpoint hypotheses.

Take any ten distinct primes >3, choose a reference sign at every nonzero magnitude, and apply the same sign rule independently of magnitudes. This keeps exactly half of all unit labels and excludes four slots globally: matching opposite magnitudes implies balancing the coarse signs, which is impossible. For a six-slot witness choose one magnitude per prime and realize the six signed labels at those magnitudes. For prime powers the same argument works for banks pulled back from the primes (choose literal ± local lifts before CRT). Extra primes can be added with unrestricted signs and three plus/three minus marks on the sextet.

## Integer replay

An exhaustive pair-sum hash on the 512 Boolean matrices gives 401 positive and 111 negative matrices, 80,601 positive unordered pairs allowing repetition, and 6,216 negative pairs. The pair-sum sets are disjoint. Even words are 010001100, 001100010, 100010001; odd words are 001010100, 100001010, 010100001. Both triples sum entrywise to 1.

The next question is not whether the four-slot test always implies a global weighted Ferrers order (it does not), but whether the availability of a short matching trade can be forced by controlling the integer heights of the available CRT representatives.
