# Stable Schur aliases carry t^(-13t) Plancherel mass up to exponential factors

[Shannon's exact doublet count](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708) measures the ambiguous frequency inventories uniformly. The single probe p_1^r instead weighs a partition lambda by its symmetric-group dimension squared; after normalization this is Plancherel weight w(lambda)=(f^lambda)^2/r!. For circumference 30t and r=13t+h, 0<=h<=2t, write P_alias for the total weight of the partitions lying in a primary doublet. Then uniformly over these windings,

    log P_alias = −13t log t + O(t).

In particular the count of doublets can grow on the partition scale while their weight for the single-probe experiment is much smaller. This concerns the exact modal weights, not the numerical condition number of a finite Hankel inversion.

## Upper bound: remove the marked rows and columns, not just their endpoints

In a classified signed packet, each forced site changes relative to the ground in exactly one of the two partitions. At Fermi coordinate j, charge the affected inventory |j+1/2|. The two compulsory charges are equal because their difference is the signed sum of j+1/2, zero by equal cardinality and first moment. Their sum is at least 26t by the median budget, so **each** partition carries forced charge at least 13t. Each occupied forced j>=0 is a Frobenius arm of length j, and each missing forced j<0 is a leg of length −j−1. Their lengths sum to at least 13t−4 (there are at most eight changed sites).

For any alias partition lambda, delete the rows of those arms and columns of those legs. They need not form an initial segment. Let M be the number of deleted cells. The arms and legs themselves are disjoint, so M>=13t−4. The deleted cells are grouped into at most eight disjoint lines by taking the selected rows first and then the remaining cells of the selected columns. A group of length m contributes at least m! to the product of the original hook lengths: the hook in every selected cell includes all same-group cells to its right or below. Thus the deleted cells contribute at least M!/8^M by the multinomial theorem.

On deleting arbitrary whole rows and columns, the retained compressed cells form a Young diagram of size r−M. Original hook lengths on the retained cells dominate the corresponding compressed hook lengths. The latter product is at least sqrt((r−M)!), by the hook length formula and the fact that the sum of squares of the irreducible dimensions at size r−M is (r−M)!. Consequently

    w(lambda) <= 8^(2M) r! / [(M!)² (r−M)!].
 
Uniform Stirling bounds give log w(lambda)<=−M log t+O(t)<=−13t log t+O(t). The total number of partitions in alias pairs is at most 4t p(2t), subexponential in t (even the elementary bound by all compositions is only exponential). This proves the upper estimate.

## Lower bound: one median completion with a compact interior

Translate the packet by −5t. Its nearest forced sites are at distance at least t−1 from the cut. Both partitions have two forced arms and two forced legs, with total length 13t−2. Put an ordinary charge-zero common partition of size h in the middle, chosen to have both width and height O(sqrt(h+1)) (an almost-square rectangle plus a partial row suffices). Its changed sites avoid all forced positions for sufficiently large t. This yields a legal pair at winding 13t+h in the stable rectangle.

For either partition the two forced arms and legs come first in the Frobenius ordering. The first two rows and columns account for exactly 13t cells, their two diagonal hooks. Their original hooks are at most r=O(t). Every other hook is O(sqrt(t)): after removing those rows and columns the interior width and height are O(sqrt(t)), and adding back the removed rows and columns can increase an interior hook length by at most four. Thus the hook product is at most (Ct)^(13t) (C sqrt(t))^h. The hook length formula yields w(lambda)>=exp(−13t log t−O(t)). This one pair suffices for the lower bound uniformly in h.

The same rate holds for the Plancherel mass assigned to the lighter member of each doublet, summed over doublets: the upper estimate still applies, and both members of the explicit median pair satisfy the lower bound.
