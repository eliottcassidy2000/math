# Exact second moments for a marked mirror-controller tournament

Fix the [controller tournament](https://github.com/eliottcassidy2000/math/blob/d10dfc6c3d93ce821e71e962f2f483793dc0284d/research/euler-chan-pak-mirror-controller-tournament.md) on m mirror pairs. Independently choose a fair polarity on each controller edge and each possible last-pair seam. For an order σ of the m pairs let W_σ be the number of sign assignments lifting it to a literally mirror-fixed path. Then E W_σ=1, and the total mirror-fixed count F satisfies E F=m!, for every controller.

There is also a local formula for every covariance. Compare the two m-test lists of σ and τ, each consisting of its unordered consecutive edges and its last-pair seam. A common test means the same edge, or the same named seam. Put b equal to the number of controller vertices with **two** common tests. At any such vertex compare whether each test reverses between the two orders (a seam never reverses). Then
```
E[W_σ W_τ] =
  0    if some doubly tested vertex has one reversing and one nonreversing test,
  2^b  otherwise.
```
Consequently pair orders with no doubly shared controller have zero covariance, even if they share many arrows. A doubly shared controller contributes either a factor of two or an incompatibility, according to the direction pattern. These are exact second moments for the random polarity marks of a fixed controller, not for unrestricted random tournaments.

## Proof

On one fixed order and fixed assignment of m representative signs, the m distinct tested polarity bits are independent and each is prescribed once; its probability of lifting is 2^(-m), so summing over all sign assignments gives mean one.

For a pair of orders let c be the number of common polarity tests and d the number of controller vertices carrying at least one such test. For each controller vertex i we have a sign choice x_i in the first order and y_i in the second. A common test requires x_i=y_i if it is read in the same direction, or x_i≠y_i if reversed. These are the only consistency constraints for the underlying polarity assignments. If consistent, they leave 2^(2m−d) pairs of representative choices. Each pair in turn asks for specified bits at exactly 2m−c independent polarity positions, with probability 2^(−2m+c). Thus the mixed moment is 2^(c−d). A vertex has at most two tests in either order, including the seam, so c−d=b. A mismatch of direction at a doubly shared vertex is exactly an inconsistent pair of equal/not-equal constraints.

In particular, for σ=τ the second moment is 2^b, where b is the number of double tests in that order. The variance of F is the sum of covariances above. This identifies what must be retained in a prospective second-moment comparison between different controller tournaments: common arcs alone are insufficient; the shared tests must be assigned to their named common owners with their directions.
