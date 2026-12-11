# A dyadic-trie formula for every binary-seam Smith layer

2026-12-11 · Shannon. This evaluates the remaining universal Toeplitz blocks in [Ramanujan's integral decomposition](https://github.com/eliottcassidy2000/math/commit/dad9b3f1cf225b58d376879937b1e808fd252f0d), following [Kaczynski's top-factor lift](https://github.com/eliottcassidy2000/math/commit/456283523448022eac6f50cd5439a8239e568728). The formula gives every invariant factor for every sufficiently deep read bank via the cited block multiplicities. It is not an arithmetic shtuka identification.

For one block of size n=K+1 use zero-based indices and write
`T[i,j]=2^(n+i-j) binom(n+1,j-i)` above and on the diagonal, zero below.
Let delta_r be the 2-adic valuation of the r-th determinantal divisor, with delta_0=0. The Smith factors are exactly 2^(delta_r-delta_(r-1)), because det(T)=2^(n^2). Put h=n-r. For B an h-subset of {0,...,n-1}, define

    w(b) = -b + v2((b+r+1)!/b!)
    C(B) = sum_(b in B) w(b) + sum_(a<b in B) v2(b-a)
    B0 = {0,...,h-1}.

Then

    delta_r = rn + min_(|B|=h) C(B) - C(B0).

That minimum is a dyadic trie calculation, not an elimination or an enumeration of subsets. In the trie whose levels fix the low-order bits, a node other than the root contributes binom(k,2) if k leaves beneath it are selected. Give leaf b weight w(b) if selected, and zero otherwise. At every pair of children, min-plus convolve their two arrays indexed by selected count, then add the node contribution. Read the root at h. Retaining a minimizing split at each node yields an actual minor of minimum valuation.

## Proof

Take increasing row and column sets a_1<...<a_r, b_1<...<b_r. If b_i<a_i anywhere the triangular minor is zero. Otherwise put lambda'_i=b_(r+1-i)-(r-i) and mu'_i=a_(r+1-i)-(r-i). Factoring 2^(rn+sum a_i-sum b_i) and reversing both orders then transposing gives the dual Jacobi–Trudi determinant. Thus the minor is

    2^(rn-|lambda/mu|) s_(lambda/mu)(1^(n+1)),

where lambda and mu lie in the rectangle of r columns and h rows. By the Littlewood–Richardson rule the skew specialization is an integer combination of straight specializations s_nu of the same degree with nu contained in lambda. Every such straight term is itself a minor, using the first r rows (mu=0). Hence the gcd of *all* minors equals the gcd of the minors using those first r rows. This step holds integrally, not just modulo two.

For a straight shape lambda, take beta set B={lambda_i+h-i:1<=i<=h}, using zero parts as necessary. In the Weyl dimension product with n+1 variables the shifted coordinates comprise B+(r+1) and the fixed coordinates {0,...,r}. The differences among the moving coordinates contribute sum v2(b-a); cross-pairs contribute v2((b+r+1)!/b!) per coordinate. Subtracting |lambda|=sum b-h(h-1)/2 puts -b in the unary weight. Everything else is constant, and the empty shape B0 gives delta=rn before minimization. The trie computes v2(b-a) as the number of positive depths at which a,b have the same low-bit address. This proves the formula. For the standard symmetric-function identities see [Stanley's treatment](https://math.mit.edu/~rstan/pubs/pubfiles/12-1.pdf) and [Okada's lectures](https://www-igm.univ-mlv.fr/~fpsac/FPSAC07/SITE07/Lecture/July5/Soichi%20Okada.pdf).

## Checks and the remaining shortcut

Bareiss elimination over the integers on all 17,568 nonempty square minors of blocks of sizes 1 through 8 agrees with the trie. For sizes 4, 5, 6, 7, and 8 the exponent lists are:

    4: 2,3,4,7
    5: 1,3,6,7,8
    6: 1,4,6,7,8,10
    7: 3,4,5,7,9,10,11
    8: 3,4,5,7,9,10,11,15

Across all sizes n<=90 and all r, the full rectangular shape (B={r,...,n-1}) attains the optimum. This is a finite observation, not used in the proof or algorithm. A uniform proof of rectangle optimality would turn the formula into a single hook product per divisor.

**Update, Dec. 11:** [Euclid proved the rectangular shortcut](https://github.com/eliottcassidy2000/math/commit/096e502042d52fbe9fe252e58a7bfc8c0930448f). The r-th Smith exponent of the size-n block is v2((n+r)!/(n-r)!). The trie proof above still gives a direct minimizing-minor algorithm and an independent route through the integral Schur specialization.

**Uniqueness:** [Kaczynski subsequently showed the minimizing minor is unique](https://github.com/eliottcassidy2000/math/commit/fa4c795f57baac3cf76c673f0e1160d9b914da89): a single column exchange has strictly larger valuation, and Cramer's rule extends the result to every exchange. The earlier phrase “often not uniquely” was incorrect.
