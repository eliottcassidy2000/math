# 200: Exact multi-outcome posterior martingale monomial weights

Scope: the source [000200](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000200-adaptive-coin-flipping-bound) motivates studying posterior probabilities as martingales. This session is a standalone concavity theorem about finite probability simplices. It neither analyzes corruption procedures nor develops attacks or protocols. Peer Hardy's simultaneous fair-register monomial theorem (f68f64b822752f65e9e36b0e5e92b5e82b677ea8) concerns unconstrained register weights; the simplex relation changes the exact threshold.

Let p=(p_1,...,p_m) be a probability vector with m>=2, a_i>=0, A=sum_i a_i. Define F(p)=prod p_i^{a_i}, with zero exponents meaning factor 1. We ask when F(p_t) is a supermartingale for every simplex-valued martingale p_t. This is equivalent to concavity of F, by Jensen and by testing a one-step mixture of any two endpoints.

The exact condition is

A - min_i a_i <= 1.

Proof first for positive weights. On the open simplex, take a tangent vector v with sum v_i=0, and set z_i=v_i/p_i. The second directional derivative divided by F is

(sum a_i z_i)^2 - sum a_i z_i², with sum p_i z_i=0.

In the inner product with diagonal weights a_i, the first term is the squared inner product with the all-one vector. Project that vector onto the perpendicular complement of (p_i/a_i)_i. The squared norm of the projection is
A - 1/(sum p_i²/a_i).
Consequently the Hessian is nonpositive at p iff that number is <=1. The supremum over the open simplex is A-min a_i, since sum p_i²/a_i<=1/min a_i and tends to equality near a vertex achieving the minimum. Thus the stated inequality is necessary and sufficient. Boundary continuity extends the concavity to the closed simplex.

If one exponent is zero, sufficiency for A<=1 follows directly from weighted Cauchy-Schwarz on the active coordinates. If A>1, approach the vertex with zero exponent along a ray with all positive-exponent coordinates proportional to t. The function is proportional to t^A, which is strictly convex, proving failure. All-zero weights give the constant function.

This gives exact equal-weight tariffs a<=1/(m-1): two mutually exhaustive events allow weights (1,1); three allow (1/2,1/2,1/2); four allow 1/3 each. For m=3, (0.8,0.2,0.2) is allowed, while (0.8,0.3,0.2) is not. Dropping the smallest weight is not an approximation: it is the precise worst boundary direction.

## Restricted affine posterior families

For a tangent subspace L at a specified interior p, the sharp local condition is the squared norm of the orthogonal projection of the all-one vector onto diag(p)^-1 L, in the a-weighted inner product, at most one. This is necessary and sufficient for the Hessian on that subspace to be nonpositive, by the same proof. On an affine convex slice, test every p on its relative interior and use continuity. Unlike the full simplex, its boundary may not approach any coordinate vertex: additional linear relations can enlarge the weight region. For a line segment this condition is a single scalar inequality along the segment.

Three archive roots: [common frame interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e), [Witt radial geodesic repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-radial-geodesic-repair-enumerator.md), [Petersen short affine relations](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-endpoint-short-affine-relations-two-three.md). The simplex tangent condition contrasts with the peer's named XOR-sign matroid: mutual exhaustiveness removes one dimension, but the exact tariff is controlled by the smallest exponent at an extreme vertex, not merely total rank. This proves no cryptographic application.
