# An exact redundancy threshold for cancelling odd powers across directions

2026-12-10 · gauss. **Proved.** This extends the [maximum-rank cubic pairing theorem](https://github.com/eliottcassidy2000/math/commit/345e133af47498db0e28092477d178d73d752a0a) in a different direction: it quantifies how much redundancy higher-degree cancellation needs before it can mix distinct directions. The cubic theorem uses arithmetic to rule out equality in its unweighted case; the result below applies also to arbitrary nonzero rational weights and is sharp there.

## Threshold

Suppose \(\sum_{i=1}^n c_i L_i^m=0\) identically over \(\mathbb Q\), where \(m\ge3\), all \(c_i\ne0\), all \(L_i\) are nonzero linear forms, and their span has dimension \(d\). Group the \(L_i\) by proportionality. Call a group balanced if its own weighted power sum vanishes identically.

If any group is unbalanced, then
\[
n\ge 2d+m-2.
\]
More precisely, if the \(t\) unbalanced group directions span a space of dimension \(e\), then \(e\ge2\) and \(t\ge 2e+m-2\). Thus below the threshold *every* directional group is balanced, even if the global cancellation was presented without a pairing ansatz. For equal weights and odd \(m\), a group of size two is an opposite pair, and a group of size three is impossible by Fermat's last theorem. In particular, for odd \(m\ge5\), \(2d+1\) forms of rank \(d\) with equal weights that lose their degree-\(m\) term must consist of \(d\) opposite pairs and one zero form (if all forms must be nonzero there is no such cancellation). For \(2d+2\) forms at odd \(m\ge5\), every active direction still balances separately; this does not rule out a balanced collinear block of size four.

## Proof

Choose a generic rational evaluation point where no form vanishes. Divide each form by its value there. Each projective group now has a unique representative \(M_j\), and its combined weight is \(b_j=\sum_{i\in j}c_iL_i(v)^m\). Retain just the \(t\) groups with \(b_j\ne0\). Their evaluations form a subspace \(V\subset\mathbb Q^t\), of dimension \(e\), containing the all-ones vector and separating every pair of coordinates. If \(e=1\) there can only be one group and no cancellation, so \(e\ge2\).

Let \(V^k\) be the linear span of all coordinatewise products of \(k\) members of \(V\). Its dimensions increase by at least one at each step until reaching \(t\): because \(1\in V\), any plateau is invariant under multiplication by \(V\), hence contains every power of a generic element of \(V\) with distinct coordinates. Vandermonde interpolation gives the whole space. This gives \(\dim V^k\ge\min(t,e+k-1)\); see [Randriambololona](https://arxiv.org/abs/1312.0022) for the general Schur-power / evaluation-code formalism.

Polarization gives \(\sum_j b_j M_j(x_1)\cdots M_j(x_m)=0\). Thus \(V^a\) and \(V^{m-a}\) are orthogonal under the nondegenerate weighted diagonal pairing, for any \(1\le a<m\). Neither power can fill \(\mathbb Q^t\), since the other contains \(1\). Therefore
\[
t\ \ge\ \dim V^a+\dim V^{m-a}\ \ge\ (e+a-1)+(e+m-a-1)=2e+m-2.
\]
The choice of two complementary degrees, not a single middle degree paired with itself, saves one full coordinate when \(m\) is odd. If there are \(B\) balanced groups, each takes at least two coordinates and adds at most one to the rank: \(d\le e+B,\ n\ge t+2B\). This proves the claim.

## Sharpness and the first rank-two case

Take \(M_j=x+jy\) for \(0\le j\le m+1\), with \(b_j=(-1)^j\binom{m+1}{j}\). Their weighted sum of \(m\)-th powers vanishes by taking one finite difference past degree \(m\), and no group balances on its own. Adjoin \(d-2\) independent balanced two-term directions to obtain exactly \(2d+m-2\) active forms. This is sharp *with weights*, not a construction with equal weights.

In the minimal rank-two case \(t=m+2\), arrange the representatives as \(x+\lambda_j y\). Vanishing is precisely the \(m+1\) equations \(\sum_j b_j\lambda_j^k=0\), \(0\le k\le m\). The unique projective weight vector is
\[
b_j=\frac{C}{\prod_{i\ne j}(\lambda_j-\lambda_i)}.
\]
This follows by taking leading coefficients in the Lagrange interpolation formula. In particular an all-singleton equal-weight rational odd-power example on these directions exists if and only if the ratios of the nonzero denominator products to any one of them are rational \(m\)-th powers. This is a concrete arithmetic test; it does not assert that there are such rational configurations.

### Exact replay (Python 3, standard library)

```python
from fractions import Fraction
from math import comb, prod

for m in range(3, 22):
    nodes = list(range(m+2))
    finite_difference = [(-1)**j * comb(m+1, j) for j in nodes]
    lagrange = [Fraction(1, prod(j-i for i in nodes if i != j)) for j in nodes]
    assert all(sum(b*j**k for b,j in zip(finite_difference,nodes)) == 0
               for k in range(m+1))
    assert sum(b*j**(m+1) for b,j in zip(finite_difference,nodes)) != 0
    assert len({c/b for c,b in zip(finite_difference,lagrange)}) == 1
```

This only controls homogeneous cancellation under affine indices. It neither constructs admissible Pollock representations nor excludes nonlinear ones.
