# The first recoloring alias in every fixed cycle-count stratum

2026-12-10. Combine [the decoded occupancy channels](https://github.com/eliottcassidy2000/math/commit/bf23745b7c51427463bffb757757e9b354e0a16b) with [the slot-polynomial encoding](tournament_recoloring_fixed_cycle_discriminant_kernel_20261210.md). This extends the exact first alias from k=q+1 to every fixed k>q, once the occupancy patterns may be read separately (e.g. by the bounded repeated-bias decoder). The claim is linear recovery of ledgers and their mixtures, not a claim that a particular pair of boards realizes every alias.

Fix q biases and k>q odd cycles. For total support d write d=3k+2N. The corresponding formal ledger is encoded by a symmetric homogeneous slot polynomial \(f(z_1,\ldots,z_k)\) of degree N as in the earlier note. Once occupations \(r_1,\ldots,r_q\) are decoded, observations are exactly the restrictions of f to arguments taking at most q distinct values, up to known nonzero monomial and integer factors. It suffices to read every positive q-part composition: specializations with fewer occupied colors are obtained by merging groups. (Every collection of k slots split into fewer than q parts can be further divided into q nonempty parts, since k>q.)

**Theorem.** In this fixed-k stratum the first nonzero kernel has total weight
\[
                         3k+2q(q+1).
\]
It is one-dimensional, generated in the slot frame by the subdiscriminant
\[
                  D_{q+1}(z)=
                       \sum_{\substack{J\subseteq[k]\\ |J|=q+1}}
                                      \prod_{i<j,\ i,j\in J}(z_i-z_j)^2 .
\]
The formula varies with k even after the total contraction loss information is fixed. It says which polynomial first becomes invisible, not how to construct all positive tournament representations.

## Forced double zeros on a minimal support of values

Let f be a nonzero kernel polynomial. Let r be the smallest number of distinct slot values on which f has a nonzero specialization, so r≥q+1. Choose occupancies \(m_1,\ldots,m_r>0\) summing to k with nonzero specialized \(g(y_1,\ldots,y_r)=f(y_1^{[m_1]},\ldots,y_r^{[m_r]})\). It vanishes on every \(y_i=y_j\) by minimality. On that diagonal all underlying slot partial derivatives inside the merged group are equal, by symmetry of f. Hence the two derivatives \(\partial_{y_i}g,\partial_{y_j}g\) there are proportional to \(m_i,m_j\). Their sum is zero (differentiate the identically zero diagonal restriction), and \(m_i+m_j\ne0\), so both vanish. Therefore \((y_i-y_j)^2\) divides g, not just its first power. Over Q these factors are pairwise coprime, so \(N\ge r(r-1)\ge q(q+1)\). The subdiscriminant reaches the lower bound: it vanishes when there are at most q distinct values, and at r=q+1 distinct group values it evaluates to \((\prod_i m_i)\Delta(y)^2\), because each nonzero term chooses one slot per group.

## Equality uses the merged-group quadratic coefficient

Suppose \(N=r(r-1)=q(q+1)\) at equality. For every positive occupancy vector m of length r the specialization is \(c_m\Delta(y)^2\), allowing c_m=0. If two groups have sizes a,b with total s, fix every other occupancy and collapse those two groups at a point y distinct from the other group values. The point of the original k-slot space at this collapse depends only on s and the other occupancies, not on the chosen split, up to slot permutation.

Now split the two values to \(y+(b/s)\epsilon\) and \(y-(a/s)\epsilon\). The group barycenter stays fixed. In the Hessian of f at the collapsed point the s-by-s block has one diagonal entry A and one off-diagonal entry B, by symmetry. The quadratic Taylor coefficient along that variation is
\[
                           \tfrac12(A-B)\frac{ab}{s}.
\]
Indeed the sum of all displacements within the block is zero, and their squares sum to \(ab\,\epsilon^2/s\). In the specialized polynomial \(c_m\Delta(y)^2\) the coefficient at \(\epsilon^2\) is \(c_m\) times a nonzero product depending on the other group values and y, not on a,b. Thus \(c_m/(ab)\) is unchanged when redistributing the fixed sum s across that pair; equivalently \(c_m/\prod_i m_i\) is unchanged. Positive compositions of k of length r are connected by such redistributions. Therefore all c_m are one common scalar times \(\prod_i m_i\).

Subtract that scalar times D_r from f. The difference vanishes on every configuration with at most r distinct values. If nonzero its first nonzero specialization would use ≥r+1, contradicting the double-zero degree bound just proved. This gives uniqueness globally, rather than just on one occupancy face.

## The next layer has exactly two channels (one if all groups are singletons)

In slot degree \(q(q+1)+1=r(r-1)+1\), the geometric kernel has dimension **one** if k=r, and **two** if k>r. The spanning forms are
\[
   D_r(z)\sum_{i=1}^k z_i,\qquad
   \sum_{|J|=r}\Delta(z_J)^2\sum_{i\in J}z_i.
\]
For k=r these coincide. The two forms respectively read the average weighted by occupancy and the average across distinct values.

For r≥3, every r-value restriction has the form
\[
              \Delta(y)^2\Bigl(\prod_i m_i\Bigr)\sum_i a_i(m)y_i,
\]
because its remaining factor is now linear. The same merged-group Hessian comparison as above says that the linear factors for two different splits \(a+b=s\) agree on the merging diagonal, after the common multiplicity product has been extracted. Therefore all coefficients outside the pair agree, and the sum of the two inside coefficients agrees. Holding m_i fixed, the other r−1 occupancies are connected by pair redistributions, so \(a_i(m)\) depends only on m_i. Relabeling groups shows this is one function A shared by all slots. Pair redistributions give \(A(a)+A(b)\) constant at fixed a+b. Comparing \((j,1)\) with \((j-1,2)\) for every \(3\le j\le k-r+1\) makes A affine on its whole allowed domain (with one or two inputs the assertion is automatic). Thus the linear specialization factors are spanned by \(\sum_i m_i y_i\) and \(\sum_i y_i\). The two displayed forms realize precisely these; they are independent once k>r by a nonconstant occupancy vector. As above these restrictions determine the whole polynomial, since vanishing for r values would force degree at least \(r(r+1)\).

For r=2, this is a direct degree-three symmetric-polynomial calculation. With k≥3 the degree-three symmetric space has dimension three, and vanishing on the all-equal diagonal imposes one nonzero equation; the two displayed generators are independent by their unequal-occupancy restrictions. With k=2 the symmetric space has dimension two and one condition. This proves the stated next-layer dimension and keeps it distinct from unmarked trace cancellations.
