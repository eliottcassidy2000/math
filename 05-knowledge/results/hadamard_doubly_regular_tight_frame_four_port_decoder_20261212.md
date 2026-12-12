# A doubly regular reference makes the four-port arrow decoder a tight frame

Use the [four-port trace differential](https://github.com/eliottcassidy2000/abstract-structures/commit/8605869ba43f06bd3f8ba29dff86eeba0dbca012): for any sign fans x,y of sum one and any unknown regular skew tournament S, the two legal port boards give a trace difference 64 xᵀSy. The choice of all these fans can itself be organized by a *known, separate* doubly regular reference of the same order n. In particular this applies on every Paley order admitting a specified Paley reference. No knowledge of the unknown arcs is used to choose these probes.

Let A be the reference skew matrix, X=I+A, J=11ᵀ, and Q=I−J/n. Each row of X is a legal ±1 fan of sum one. Read all off-diagonal entries of B=X S Xᵀ, after dividing the trace differential by 64. Then
```
XᵀX = XXᵀ = (n+1)I−J,     B1=0,
S = Xᵀ B X / (n+1)^2.
```
The quadratic identity uses A²=J−nI. The decoder uses S1=0 and therefore XᵀX S= (n+1)S. On 1⊥ the reference rows give a tight frame with squared singular value n+1. The row norms and overlaps are exact, not an asymptotically random conditioning assertion.

## Exact and noisy observation budgets

In the noiseless case omit all n−1 probes touching one chosen row; recover those entries by B1=0. The remaining binom(n−1,2) readings match the dimension of the vector space of real skew matrices with zero row sums, so this is optimal for uniform linear reconstruction on that space (not asserted optimal on the finite tournament subset).

For bounded additive error keep the full fan bank. If the error per measured entry after division by 64 is at most ε, then the error in each decoded entry is at most ε n(n−1)/(n+1)², by the explicit inverse with sign entries and no measured diagonal. Thus ε<1 permits plain sign rounding, uniformly in n. The Frobenius error is at most ||error||_F/(n+1) for skew errors: on the skew space, matrix components involving the constant line contract no less than the two-centered block. Equivalently this follows by the operator norm of X, √(n+1).

More strongly, the full bank corrects *one arbitrarily wrong pair reading*, with no magnitude bound. A single erroneous skew pair of size e produces the syndrome e(e_i−e_j) in its row sums (the e_i are coordinate vectors), identifying both indices and the signed correction. This is exactly the real cycle-space code on the complete graph: its nonzero row-balanced skew vectors have support of at least three edges, because every vertex of a nonzero balanced support has degree at least two; a directed triangle attains three. Conversely every row-balanced skew matrix B is in the image of some real row-balanced S under this invertible transform. Puncturing a single read of this particular full bank destroys that one-error guarantee on the real space: a triangle containing the omitted read leaves just two changed reads. The one-error guarantee on actual tournament boards follows from the real-space decoder.

This separates the two operations in the earlier spectral dictionary: the four-port comparator extracts a signed bilinear form, and the independent reference tournament supplies an integrally valid, well-conditioned bank of ways to observe it.
