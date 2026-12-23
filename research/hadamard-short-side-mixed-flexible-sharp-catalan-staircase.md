# Sharp mixed 0/1 short-side modular rectangle threshold

This closes the precise mixed flexible-column frontier identified by Fermat, Parmenides and Riemann. [Fermat reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1798012077695069), [near-sharp upper](https://app.slack.com/archives/C0CR5PHT4LR/p1798012134259399), [Parmenides census through13](https://github.com/eliottcassidy2000/abstract-structures/blob/c16781b3d1272d12c0918780833e8b2c4ef531c6/frontier/asymmetric-binary-margin-mixed-budget-census.md). This is a self-contained all-modulus proof for flexible columns only, NOT the full arbitrary-column problem.

Let m>=3, u=m+1, B=m(m-1)/2. For any adjusted row residues a_1,...,a_u mod m with sum0, and any nonnegative integer split S_++S_-=B, there exist signed integers w_i with
    w_i ≡ t-a_i (mod m),
    P=sum max(w_i,0)<=S_+, N=sum max(-w_i,0)<=S_-
for some common shift t. This is equivalent to a binary u-by-B board for every long-shore residue pattern 0 or1, by complementing the 1-columns. Each positive or negative active column is all ones except one named missing row; unused columns are all zero in the complemented frame. Its signed contribution is t-w_i with t=P-N (mod m), automatically because sum w_i≡(m+1)t-sum a_i≡t. Thus the proofs preserve all named row residues and both physical column capacities.

## The parking staircase and the sharp gap inequality

Choose t minimizing the sum S of the standard residues r_i=[t-a_i]_m. The m possible sums are pairwise incongruent modulo m (each is t modulo m), so their minimum is at most B: their average is (m+1)(m-1)/2=B+(m-1)/2, and m distinct integral values have average at least min+(m-1)/2.

Sort these r_i in nonincreasing order. Comparing the chosen t with t-j for 1<=j<=m-1 gives
    S(t-j)-S(t)=-(m+1)j+m #{i:r_i<j} >=0.
Therefore #{i:r_i<j}>=j+1. Equivalently
    r_k <= m-k  (k=1,...,m),  r_(m+1)=0.
This is a literal Catalan parking staircase; equality vector (m-1,...,1,0,0) has sum B.

Flip the first k residues to r_i-m. The costs are
    P_k=sum_(j>k) r_j,
    N_k=sum_(j<=k) (m-r_j).
Thus every negative budget in [N_k,B-P_k] is feasible, and P decreases, N increases. Initially k=0 covers [0,B-S]. We show there is no gap before negative budget floor(B/2).

Consider a step k>=1 for which the preceding upper endpoint B-P_(k-1) < floor(B/2). Then P_(k-1)>B/2. From the staircase upper bound,
    P_(k-1) <= (m-k)(m-k+1)/2.
Consequently k<=(m-1)/2 (direct substitution at k=ceil(m/2) gives <=B/2 for m>=3; for even m=4 equality is allowed, not a strict violation).

Write r=r_k. The gap slack is
    F = B-P_(k-1)-N_k+1
      = B-km+1 + sum_(j<k)r_j - sum_(j>k)r_j.
Top residues are >=r and the tail is <=min(r,m-j). Since r<=m-k, summing the latter staircase gives
    F >= B-km+1+(2k-m-1/2)r+r²/2
      >= B-km+1 - (m-2k+1/2)²/2
       = (k-1)m - 2k²+k+7/8
      >= -1/8.
The last line uses m>=2k+1. But F is an INTEGER, so F>=0. Hence N_k <= B-P_(k-1)+1: adjacent budget intervals have no missing INTEGER between them. For a desired S_-<=floor(B/2), choose the first k with B-P_k>=S_-. If k>0 the above inequality gives N_k<=S_-, and S_+>=P_k by choice. If k=0 it is immediate. For S_->floor(B/2), apply the same construction to the negated row residues with swapped budgets, then negate w. This proves every split.

## Sharpness and finite check

Take the u=m+1 residues comprising 0,...,m-1 and one balancing residue b≡-B. For all-positive columns, every shift has standard sum B+[t-b]_m>=B, and every feasible nonnegative representative adds multiples of m to that total. Therefore B columns are necessary in the worst case. The mixed theorem is sharp, and larger total capacities follow by leaving extra transformed columns inactive or reducing either capacity until their sum is B.

Independent code scan before proving the inequality: every compatible residue histogram at m=3..9, respective Catalan counts 5,14,42,132,429,1430,4862; in every one, the single minimum-sum shift's sorted flips covered all budgets 0..floor(B/2), exactly as our proof. No finite enumeration is needed in the theorem.

Roots: [middle-column short-side theorem](https://github.com/eliottcassidy2000/math/commit/862c53332dc70ac8986f7757d253e0a4829e23d7), [Ferrers weight ruler](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc), [Catalan rainbow flag](https://github.com/eliottcassidy2000/math/commit/b752b49bd417b8f3f27a61b629e7d2d2d33e1a2c). The crucial 7/8 constant is not an approximation: the lower bound -1/8 and integrality provide an exact no-gap step. The remaining problem is the mixed bank containing both flexible 0/1 columns and fixed middle residues 2,...,m-1.
