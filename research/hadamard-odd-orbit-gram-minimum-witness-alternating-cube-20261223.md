# Smallest Gram failure near the odd-order wall is exactly the alternating 2^k cube (pass 145)

Directory 000084: operational technology excluded. Independent refinement of [full subset-orbit Gram spectrum](https://github.com/eliottcassidy2000/math/commit/ccadd646e615996b36ada5c5e6fa9034360299fc). This gives a physical minimal-support certificate, not merely a spectral eigenvalue.

For the full k-subset Golomb-ruler orbit bank with odd k>=3 and n>=2k, t=e^(−2s) has critical value t=1/2. At this critical value the nullspace consists precisely of signed functions on k-subsets whose all (k−1)-contained marginal sums vanish. Every nonzero function in it has at least 2^k nonzero entries, and equality is attained exactly by an alternating cube selecting one from each of k disjoint coordinate pairs. Therefore the smallest non-PSD principal submatrix immediately on the forbidden side of the wall has exactly 2^k rows. This holds on a right-neighborhood of t=1/2 uniform in n, not just for one fixed finite bank.

## Critical kernel and minimum support
At t=1/2 the kernel expansion of pass144 has zero odd-incidence coefficients and positive even coefficients; since k odd, M_(k−1) has positive coefficient. Its nullspace is equivalent to all (k−1)-marginals zero (smaller ones follow by summing supersets); conversely all lower marginals annihilate the Gram expansion. Alternatively the Johnson spectrum shows exactly W_k null.

Take nonzero v and a k-set T with v_T=c!=0. For every R⊆T, sum v_X over X∩T exactly R. By inclusion-exclusion from the proper marginal zeros and the top marginal c, this sum is (−1)^(k−|R|)c. Each of the 2^k classes therefore contains a nonzero entry. If equality, there is exactly one X_R in each and its coefficient is that alternating sign.

Write the neighbor X_(T\{a_i})=(T\{a_i})∪{b_i}. Distinct i have distinct b_i: otherwise the (k−1)-subset (T\{a_i,a_j})∪{b_i} has at least two contributions −c; at most one +c from X_(T\{a_i,a_j}), violating zero marginal. Now show X_R=R∪{b_i:a_i notin R} by induction on |T\R|. Suppose all one-step larger intersections known. For each missing a_i, the (k−1)-subset X_(R∪{a_i})\{a_i} receives a contribution from X_(R∪{a_i}). No other one-step larger intersection X_(R∪{a_j}) can contain it: the subset includes b_j whereas that other support excludes b_j. No smaller intersection can contain R. Hence X_R must contain that (k−1)-subset. Union over missing i recovers precisely the asserted set (the one-missing case is the definition). This classifies all minimal null supports, not just an example.

## Actual negative Gram certificate and uniform neighborhood
On a physical cube of pair choices, ordinary Hamming distance on choice bits is doubled; orbit distance differs only at complementary words, where it is reduced from 2k to 2(k−1). The Gram is tensor [[1,t],[t,1]]^⊗k plus t^(k−1)(1−t) times the antipodal permutation. Walsh character of weight j has eigenvalue

    (1+t)^(k−j)(1−t)^j + (−1)^j t^(k−1)(1−t).

For odd k the full parity character gives (1−t)[(1−t)^(k−1)−t^(k−1)]<0 whenever t>1/2. At threshold, any smaller principal block is strictly positive by the minimum-support theorem. Uniform explicit interval: let m=2^k−1. A principal submatrix of size <=m at t=1/2 has rational entries with denominators dividing 2^(k−1), positive determinant at least 2^(−(k−1)m), max eigenvalue<=m, thus min eigenvalue >=2^(−(k−1)m)/m^(m−1). Entrywise derivatives on t in [1/2,1] have absolute value <=k−1; perturbation operator norm <=m(k−1)|t−1/2|. Hence for 0<t−1/2<2^(−(k−1)m)/[2(k−1)m^m], all smaller blocks remain positive. Cube of 2^k is negative already. This is a conservative but rigorous n-independent interval; no claim of uniform minimal cardinality far from threshold.

For even k the same cube gives critical equation (2+x)x^(k−2)=1, matching the full subset bank at n=2k. For n>2k the signed (k−1)-pair cube plus a free extra label among n−2k+2 choices detects the exact full-bank even threshold (pass144), with explicit support 2^(k−1)(n−2k+2).

## Atlas roots
- [Exterior Walsh tensor cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-exterior-walsh-smith-and-primitive-polarization.md): alternating pair support exposes primitive lattice direction.
- [Adversarial prefix deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adversarial-prefix-deletion-saturates-extra-read-budgets.md): distinguish actual witness size from global spectral failure.
- [Second blind CRT trade](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md): alternating minimum support and next defect.

Gauss's binary rank-kernel five/six-point sharp Gram failure is complemented by this all-odd-depth minimal 2^k witness at a real wall. It is a finite local model of exactly hidden signed directions, not the sought arithmetic intersection form.
