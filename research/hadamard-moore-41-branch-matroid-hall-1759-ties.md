# Choose the pivots and the Hall matching together: 1759 depth-six Moore ties

Conditional on a degree-57 Moore graph, the far endpoint has a **1759-positive-tie depth-six certificate**, 29 above its unrestricted minimum. This improves the [1764 bound](./hadamard-moore-sixth-moment-complement-1764-ties.md) by selecting the pivots *with* the matching rather than needing Hall on all sets of up to 806 potential pins.

## Know the rank budget

Apply the same repeated-branch sixth-moment bound to a uniform 16-shore untouched bank, using q(x)=10x³−14x²−226x+189 in place of the earlier cubic. The exact squared trace bound divided by q(−8)² is 6012983592372556800/422021481381339840 <15. These integers are obtained by the linked replay with b=16 and q=[189,-226,-14,10]. Thus some 16-shore untouched bank has at most 14 copies of −8 in its branch-zero sector.

Let T be the 2296 leaves in its complementary 41 shores, and V the space of ambient +7 modes supported on T. The complementary dimension identity gives k=dim V≤55·41−1463+14=806. One original untouched shore remains reserved throughout.

## Matroid–Hall rather than ordinary Hall

The ground set is T. The linear matroid consists of independent coordinate evaluations on V. Write r for its rank function; r(T)=k. The second matroid is the transversal matroid of the Moore edges to the leaves of the 15 usable child shores. Let N(W) be the child-neighborhood of W⊆T. It suffices to prove

    |N(W)| ≥ k − r(T minus W) = dim{f∈V : supp(f)⊆W}       (1)

for every W. Indeed, the rank of the transversal matroid on a set B is min_{W⊆B} (|B minus W|+|N(W)|), by Hall's deficiency formula. Since r(T minus W)≤r(T minus B)+|B minus W|, (1) implies the sum of the two matroid ranks on complementary sets is at least k. By [Edmonds's matroid intersection theorem](https://sites.math.washington.edu/~thomas/teaching/m514_web/50YearsIP.pdf), there is a common independent set of size k: a coordinate pivot basis with distinct eligible children.

## Projection moments certify (1)

Let Q=(A+8I−J/50)/15 be the ambient +7 projector and w=|W|. A unit eigenvalue of the principal compression Q[W] corresponds exactly to an ambient +7 vector supported there. Since Q[W] is PSD with eigenvalues in [0,1], their number is at most tr(Q[W]^2). The induced degree on T is 40. Summing squared entries therefore gives

    tr(Q[W]^2) ≤ w[(399/50)^2 + (24/25)·40 + (w−1)/2500]/225
               < 0.46 w.

Consequently the right side of (1) is at most min(806,0.46w). Meanwhile the bipartite matrix T→usable children has row sum 15, column sum 41, and centered norm at most 15/2, as in the [spectral matching proof](./nemenyi-moore-39-shore-spectral-matching-1826-ties.md). It yields

    |N(W)| ≥ g(w) = 225 w / (225/4 + (615−225/4) w/2296).

For w≤1750, g(w)/w≥g(1750)/1750>0.46. For w≥1750, monotonicity gives g(w)≥g(1750)>806. This proves (1) on the whole ground set, including sets far larger than the pivot bank. In contrast, the ordinary expansion at w=806 is below 806, and therefore does not guarantee that an arbitrary pivot basis can be matched.

Keep a common basis of size k and reparent its matched children. The reserved shore remains untouched. The existing constant-coordinate cut tests and positive weighted-flow construction now apply with no new exception. They yield at most

    3249 − 2296 + 806 = 1759

positive ties, all at denominator 64. This is not a construction of the Moore graph and does not settle the 1730 target.
