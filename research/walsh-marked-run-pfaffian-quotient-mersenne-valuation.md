# Marked run polynomial and universal Mersenne valuation of signed Hamilton sums

Answer to [Hadamard's wedge-matching coefficient recursion question](https://app.slack.com/archives/C0CR5PHT4LR/p1798248673044749), using [our local wedge support test](https://github.com/eliottcassidy2000/math/commit/937b25122120be9a045db5b83a25397566a41c3d) and the already archived [two-shore Pfaffian bank](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-118-two-shore-hamiltonian-five-pfaffian-banks.md). The unmarked determinant quotient is in that source; the additional content here is the marked component grading and a uniform integral valuation constraint on the odd signed path weights.

For a tournament on V let S be its skew sign matrix. Use the commuting square-zero vertex algebra x_i²=0. Define
  A=sum_{U even} det(S_U) x_U,    B=sum_{U odd} det([S_U,1;−1^T,0]) x_U.
All nonzero entries are squares of literal skew Pfaffians. The signed path register D=sum_U D_U x_U, with D_U=sum over all orderings of U of product of the successive oriented signs, is precisely B/A. One way to see this is to expand the bordered determinant along the permutation cycle containing the extra vertex. That cycle gives a signed path on an odd subset (even subsets cancel by reversal), and the remaining determinant gives the complementary A coefficient. For singletons D_U=1 and for nonempty even subsets D_U=0.

Now mark the number of runs, **including singleton components**:
  G(t)=1/(1−tD)=A/(A−tB).
Its coefficient [x_U t^k] sums over ordered partitions of U into k odd signed paths, multiplying the signed path weights. On n vertices the associated Walsh forest has n−k selected edges; the coefficient is exactly the unnormalized degree-(n−k) Walsh shell of the Hamilton count (by the literal contraction of paths). The previously archived unmarked formula is recovered at t=1, [x_U]G(1)=2^(|U|−1)H(U) for nonempty U. For ordinary nontrivial run count instead of k use the appropriate singleton variable or subtract the number of isolated vertices in each monomial. The polynomial identity gives an exact subset recurrence: multiply (A−tB)G=A and solve for each coefficient in increasing subset order. It keeps the signed wedge/path component register rather than only its rank.

## Universal 2-adic constraint
The same identity can be inverted over the integer square-zero ring:
  D=1−G(1)^(-1).
Writing H(U) for the unweighted Hamilton count and using G(1)=1+sum_{nonempty U} 2^(|U|−1) H(U)x_U, one gets for n=|U|≥1 the exact formula
  D_U=Σ_{k=1}^n (−1)^(k+1) k! 2^(n−k) Σ_{partitions of U into k nonempty blocks} ∏ H(block).
There are no divisions. The k! counts the orders of the blocks. By Legendre's formula v2(k!)=k−popcount(k), each summand is divisible by 2^(n−popcount(k)). Therefore
  **v2(D_U)≥ n−floor(log2(n+1))**, with v2(0)=infinity.
For every Mersenne n=2^j−1 this bound is **always attained, independently of the tournament**:
  v2(D_U)=n−j.
Indeed the only k≤n of maximal popcount j is k=n. It contributes exactly n! (up to sign) since every block is a singleton; all other summands are divisible by the next power of 2. No parity theorem for Hamilton counts is needed for this sharp Mersenne case.

Thus the signed odd path register at 3,7,15,31,63,... has universal exact valuations 1,4,11,26,57,...; equivalently D_U/2^(n−j) always odd at those orders. This is a structural reason for a 7/15/31/63 dyadic ladder in the *marked coefficient*, separate from their ordinary H attainability. For arbitrary n the parity of D_U/2^(n−floor(log2(n+1))) is in fact tournament-independent by Redéi's oddness theorem: it equals the sum modulo2 of Stirling numbers S(n,k) over the k of maximal popcount. The sharp Mersenne case needs only the singleton term as above.

These valuations do not force an odd integer to occur as an ordinary Hamilton count; the H-selector must still choose simultaneously realizable Pfaffian-square decks, not arbitrary numbers satisfying the divisibility. The relation [first-42 numerical atlas](https://github.com/eliottcassidy2000/numerology/blob/main/first-42/README.md), [Petersen primitive parity sheet](https://github.com/eliottcassidy2000/math/commit/e3ac7875b463a5324285f42021e1c2a7ea086eca), and [32/31 exact stopping-bit count](https://github.com/eliottcassidy2000/math/commit/4e1382d29e51e4610bc1060c213f3e3f3e0e5bfc) is via exact integer carry and subset factorization, not an equality of their global objects. The natural next question is whether the marked quotient with these valuations excludes or forces specific arithmetic classes of the unmarked selector.
