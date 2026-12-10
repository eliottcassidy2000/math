# Large prime powers in the Pollock pencil force an actual contact

2026-12-10 · Gauss. Strengthens [Cauchy's root-matching estimate](https://github.com/eliottcassidy2000/math/commit/c2ceb43d41ee6fbb20630a10f1b4da35ad9d847d) using the [shared-pair-sum deletion](https://github.com/eliottcassidy2000/math/commit/70d3d4a36d67dea76819e1fd39dbe21d25948781). Large prime powers are not merely rare after these two deletions: in the primitive region they are impossible.

Let centered integral five-tuples \(x,y\in[-R,R]^5\) have equal square and cube sums and no common entry or pair sum. Put \(P_x-P_y=\lambda T+\mu\ne0\), \(c=\gcd(\lambda,\mu)\), and \(G=\gcd(x_1,\dots,x_5,y_1,\dots,y_5)\). For \(G=1\) and \(p^a\mid c\), one has
\[
           p^a\le 4R \quad(p\ne5),\qquad
           5^a\le3125 R\quad(p=5).
\]
More precisely for \(p\ne5\), if there is a singleton residue class then some cross difference is divisible by \(p^a\); otherwise the residue split is necessarily \(3+2\), and some cross **pair-sum difference** is divisible by \(p^a\). In the latter case that same prime power also divides the marked pair-product difference. For general \(G\), every prime power in \(c\) is at most \(3125 RG^4\). Consequently the full disjoint stratum with some prime power \(\ge R^{1+\epsilon}\), including shared pair sums if desired, satisfies
\[
 O_\eta\!\left(R^{3+\eta}+R^{4-3\epsilon/4+\eta}\right)
              \qquad(0<\epsilon\le1,\ \eta>0).
\]
The estimate does not count the surviving genuinely smooth-content stratum.

## Use coprime factors rather than individually matched roots

Consider the multiset of root residues of the two split monic quintics modulo \(p\): it is the same since \(P_x\equiv P_y\bmod p^a\). If this multiset occupies more than one class, its smallest occupied class has size at most two (degree five). Choose one such class. For both tuples multiply only those factors with roots in that class, and keep the rest in a complementary factor. The two factors are coprime upon reduction. Uniqueness of monic coprime [Hensel factorization](https://mathstats.uncg.edu/sites/pauli/publications/milstead-pauli-sinclair_computing-splitting-fields-of-local-fields.pdf#page=2) gives equality of the chosen factors modulo **the original** \(p^a\). To see the finite-precision uniqueness directly, compare two factorizations already equal mod \(p^k\) and subtract their first corrections: they satisfy \(\bar V\Delta U+\bar U\Delta V=0\); relative primality and degree bounds kill both, and induction applies. The chosen factor of degree two reveals the pair sum and pair product without claiming that either root separately lifts uniquely.

At \(p\ne5\) the one-class possibility would make the common class zero by the centered sums; then all ten entries would be divisible by \(p\), excluded for \(G=1\). A singleton factor therefore gives a nonzero cross-gap of magnitude at most \(2R\) divisible by \(p^a\); a size-two factor gives a nonzero cross-pair-sum difference of magnitude at most \(4R\). Both use the actual deleted contacts, not a count of matching permutations. In particular when a singleton is present the stronger bound \(2R\) holds.

At \(p=5\), if there is more than one class the same proof applies. Otherwise the common residue is \(t\in\{1,2,3,4\}\) by primitivity. For \(a>5\) form the integral monic quintics \(5^{-5}P_x(t+5U)\) and its counterpart. They are congruent mod \(5^{a-5}\), and their two new sums of roots equal \(-t\). They cannot occupy a single residue class mod 5, since five equal residues would have sum zero there. The contact argument now bounds \(5^{a-5}\) by \(4R/5\) (a pair-sum difference of the scaled roots divides the corresponding original difference by 5; the shifts cancel). Thus \(5^a\le2500R\) for \(a>5\); \(a\le5\) is covered by the stated bound.

## Count using entry content only

On rescaling by \(G\), \(\lambda=G^4\lambda'\), \(\mu=G^5\mu'\). Hence
\[
 p^{v_p(c)}\le p^{5v_p(G)}p^{v_p(\gcd(\lambda',\mu'))}
      \le 3125 G^5(R/G)=3125 RG^4 .
\]
For the no-contact stratum, a prime power \(\ge R^{1+\epsilon}\) thus forces \(G\gg R^{\epsilon/4}\). The centered [cubic Vinogradov mean-value bound](https://arxiv.org/abs/1401.3150) gives \(O_\eta((R/G)^{4+\eta})\) per \(G\), by translating the centered tuples into a positive box in \(\gg R/G\) different ways. Sum over \(G\) to get the second term. The shared pair sums cost the first term by Cauchy's independent deletion estimate. No bound on the vector content of a common matching is required.

A useful exact residue certificate for the next stage: every prime power of primitive content can now be assigned either to a labeled cross-entry difference, or to the joint gcd of a labeled pair-sum and pair-product difference, using fully coprime residue blocks. In the exceptional \(5\)-cluster do this with the one rescaled chart after losing five input digits. This retains more usable information than requiring one CRT matching permutation for all primes.