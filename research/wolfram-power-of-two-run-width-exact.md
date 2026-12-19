# Exact ancestry width for a power of two of runs

In the [frozen-block carrier for Rule 210](https://github.com/eliottcassidy2000/math/blob/f6b37f0a015de8217291221fedb99e88656e1ff6/research/wolfram-rule210-complete-two-run-ancestry.md), r≥1 and d≥0, the shortest span of a target with exactly 2^r one-runs admitting d finite inverse steps is **1+2s**, where s is the least integer ≥d having exactly r ones in binary. Thus the Pascal row attaining the width is not just a construction: no other tail of that weight is shorter. Reflection gives Rule 154.

## Polynomial theorem

Over F₂ let v(P) be the multiplicity of 1+X and wt(P) the number of nonzero coefficients. A polynomial with wt(P)=2^r and v(P)≥d has degree at least s. Attainment follows from P=(1+X)^s, by Lucas or by expanding the product of the separated powers of two.

First, for any nonzero P, wt(P)≥2^popcount(v(P)). Induct on its degree. At the largest power T of 2 ≤ deg P, split P=A+X^T B with both halves of degree <T. If A=B, then P=(1+X)^T B, the weight doubles, and T contributes one new bit to the multiplicity. Otherwise Q=A+B≠0 has v(Q)=v(P)<T because P=Q+(1+X)^T B. Also wt(Q)≤wt(P). Induct on Q or B; constants supply the base case.

Now induct on deg P for the stronger degree statement. If v(P)≥T then A=B. The half B has exactly 2^(r−1) terms and multiplicity at least d−T. If d<T take threshold 0 for B instead. Induction provides a number u≤deg B, with r−1 bits and u≥max(0,d−T). Consequently T+u≤deg P has r bits and is ≥d. This includes the constant half case with r−1=0, where u=0.

Otherwise d≤v(P)<T. If some s in [d,T−1] has r bits, we are done since T≤deg P. If none does, the largest r-bit number below T falls below d. Such a largest number exists: v(P)<T and wt(P)=2^r imply by counting coefficient sites that r≤log₂ T unless wt(P)=2T. In the latter case P fills every site 0 through 2T−1, so v(P)=2T−1≥T, a contradiction. Every integer in [d,T−1] now has at least r+1 bits: a number with fewer bits cannot exceed the largest r-bit mask below T. The first inequality would give wt(P)≥2^(r+1), impossible. This proves the theorem. For the boundary r=0 the sole feasible d is 0 and the degree minimum is 0.

The physical carrier has one anchored block plus the other occupied polynomial positions as singleton runs; lengthening the block cannot shorten the span. This gives the span formula. No claim is made about words outside this carrier or the Rule 30 center.
