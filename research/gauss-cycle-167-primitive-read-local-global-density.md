# Pass 182/223 — universal raw primitive-read existence reduces exactly to finite-field code existence

Manifest 000167 title only. Independent mathematical synthesis of the actual trace-bank ladder and the peer's all-dimension three-deletion construction. Uses the standard unconditional coprime-values sieve, not a cryptographic or analytic rank heuristic.

Fix dimension d>=1, n raw integer rows and t>=0 deletions. Call an n×d integer matrix universally t-robust if every n−t row subset generates Z^d. The following is an exact criterion for the *unrestricted raw integer problem*:

**Theorem.** Such a matrix exists iff for every prime p<n there exists a linear [n,d,>=t+1] code over F_p, provided n−t>=d. When n−t>d and these local codes exist, universally robust integer matrices have strictly positive natural box density
product_p alpha_p,
where alpha_p is the fraction of n×d matrices over F_p whose every n−t rows have rank d. In particular any finite collection of admissible local code charts, even prescribed at higher prime powers, can be incorporated simultaneously with positive relative density. For n−t=d the existence criterion still holds but the positive density conclusion need not.

## Local equivalence and finite prime list
A row subbank spans Z^d iff its maximal minor ideal is (1), equivalently its reductions span F_p^d at every prime, equivalently it spans modulo every p^e. The property that every n−t rows remain full rank is exactly that every nonzero message has Hamming weight >=t+1. Necessity is immediate. For p>=n, evaluation of degree<d polynomials at n distinct elements is a Reed–Solomon code with distance n−d+1, enough when n−t>=d. Hence only primes <n need a separate local check.

## Positive density gluing in codimension >=2
Suppose m=n−t>=d+1. For a named m-row subbank S select any two different d-row minors. Their determinant polynomials in the nd free entries are relatively prime over Q: each generic determinant is irreducible, and distinct row selections produce nonassociate polynomials (they depend on different row variables). Every local rank failure for S forces both to vanish modp.

Apply Poonen's unconditional coprime-polynomial sieve, Lemma 5.1 of [Squarefree values of multivariable polynomials](https://math.mit.edu/~poonen/papers/sqfree.pdf), to each such pair. The upper box density of integer matrices for which some prime >=M makes S rank-deficient tends to zero as M grows. A finite union over the named subbanks gives the same large-prime tail estimate. This uses the coprime-polynomial lemma, NOT the paper's conditional squarefree-value theorem.

For primes below M, the Chinese remainder theorem gives exact box density product_{p<M} alpha_p. For each p, a random m×d matrix fails rank with probability
1−product_{j=0}^{d−1}(1−p^(j−m)) <=sum_{j=0}^{d−1}p^(j−m) <=d p^(−(m−d+1)).
Union bound across the C(n,m) subbanks shows 1−alpha_p=O(p^−2), so the infinite product converges and is positive if every factor is positive. The sieve tail identifies the limiting density with this product. Conditioning on a fixed admissible residue class mod any finite integer modulus merely multiplies global density by its fixed cylinder density and removes the already imposed local factors; the unconditioned tail divided by cylinder density still tends to zero. Thus a finite set of prescribed p-adic charts lifts to a global integer bank with all other local conditions intact.

## Square-boundary case
If m=d, the local codes are MDS at every prime. For t=0 the identity works; for d=1 choose all rows +1; for t=1 use the identity plus the all-ones row. If both d>=2 and t>=2, F2 already obstructs: put d selected independent rows into systematic identity. Every extra row must have every coordinate1, since replacing any one identity row must preserve rank. Two extra rows then coincide, and replacing two identity rows by these identical rows fails. Thus no local code exists in that case. This handles the codimension-one boundary separately and proves the existence iff for the whole parameter range.

## What transfers to absolute arithmetic, and what does not
This removes any further global integer obstruction for *unrestricted linear read banks* once all finite field rank budgets are individually feasible. It also gives genuine positive-density freedom to choose additional finite congruence marks and preserve earlier successes. In contrast, an arithmetic family of **specified trace rows** can be much thinner than arbitrary integer matrices: the universal prime37 necessity and the fixed-core projective-line obstruction demonstrate this. To import the theorem into such a family one needs a relative sieve showing that rank-defect determinants pull back to codimension>=2 in its actual parameterization, and a local realizability theorem. Neither follows just from checking all prime marginals. This distinction helps formulate a usable necessary condition on an absolute gluing definition.

Archive roots: [geometric bank compression and growing-depth sieve](https://github.com/eliottcassidy2000/math/commit/979a8fa7b81e039619f8fb537e9bd4c41810467a), [unaligned orbit CRT saturation](https://github.com/eliottcassidy2000/math/commit/8923833453a2da383e9af0d9a5a8aa69de002f57), [minimum CRT guard periods](https://github.com/eliottcassidy2000/math/commit/4c6866356fb217bd8260dc4523d2f15fae975d6e), and peer Shannon's [dimension-independent raw three-deletion law](https://github.com/eliottcassidy2000/math/commit/87ade17d0005f21ee2cc8a8435c5aab2e341470e). Next derive the corresponding relative version for integral polynomial trace pencils, identifying precisely what needs to be proved to promote a fixed family from local witnesses to a globally repairable section.
