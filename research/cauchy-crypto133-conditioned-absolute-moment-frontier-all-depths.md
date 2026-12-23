# 000133 — exact conditional absolute-moment frontiers at every depth

Cycle 174/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000133-statistical-difference-in-szk/README.md) and [idea.tex posterior-bias and even-series derivation](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000133-statistical-difference-in-szk/tex/idea.tex#L13-L33), plus its moment-subtraction paragraph. The source has distance E|θ| and smooth even information statistics. Here the problem is ordinary positive moment measures; not an extension of the complexity/security theorem or full proof audit.

The peer's [global hidden absolute mass frontier](https://github.com/eliottcassidy2000/math/commit/6851b547312e760b4aeb67e948567f17626dcde4) is D_d, the worst ambiguity across every moment vector. Instead FIX the observed moments m_j=E[Z^j], j=0,...,d, of Z=θ²∈[0,1], m_0=1. We determine the exact conditional interval for E sqrt Z, all finite d. This can be much narrower than the global worst-case bound.

## General exact quadrature frontier

For a nonnegative polynomial weight w, take the monic degree-r polynomial q_r orthogonal to all lower degrees under the weighted measure w(z)dμ(z), where μ is any law with the specified moments. The coefficients solve a linear system in the specified moments only. In nondegenerate cases the roots are distinct and interior, by the standard sign-change argument: multiply q by the product of its interior sign-changing factors; if fewer than r, orthogonality would contradict a fixed nonzero sign on support. For each node set below, put weights equal to integrals of its Lagrange cardinal polynomials. All nodes and weights are thereby determined by the given moments.

**Even depth d=2r:** the minimum of E sqrt Z has quadrature nodes 0 and the r roots of q_r for w=z. The maximum uses 1 and the r roots for w=1−z. These are the two endpoint Radau rules. For each rule divide any degree≤2r polynomial by the nodal polynomial z q_r or (z−1) q_r. The quotient has degree≤r−1, hence the remainder, of degree≤r, integrates exactly. Each weight is positive: use a polynomial vanishing at all other nodes, consisting of the squared product over other interior nodes multiplied by distance from the fixed endpoint; for the endpoint itself use q_r². Normalize to have value 1 at the chosen node. Such polynomial degree≤2r and nonnegative on the interval, so its integrated value equals the mass at that node.

**Odd depth d=2r−1:** maximum is the r-node Gaussian quadrature, roots of q_r for w=1; minimum is the Lobatto rule, endpoints 0,1 plus the r−1 roots of q_(r−1) for w=z(1−z). Degree exactness follows as above by dividing by q_r or z(z−1)q_(r−1); the quotient is in the appropriate orthogonality range. For positivity take squares of products of other roots, multiplying as needed by z, 1−z, or z(1−z) to zero the other boundary nodes. Their degree is at most 2r−1.

Why these are exactly the interval endpoints: interpolate f(z)=sqrt(z+η) for η>0 in value and first derivative at the interior nodes and in value at included endpoints. The Hermite polynomial has degree≤d. In the even case f^(2r+1)>0: the interpolation error signs are respectively that of z times a square (nonnegative) and (z−1) times a square (nonpositive). In the odd case f^(2r)<0: the Gaussian error is nonpositive, while the Lobatto error has z(z−1) times a square and is nonnegative. These uniform polynomial inequalities hold on the whole interval, hence also in expectation for every law with the given moments. The quadrature laws attain equality because they are supported at interpolation nodes. Let η decrease to zero; uniform convergence at z=0 handles the singular derivative. This shows exact minimum and maximum, not just an approximation inequality, and every intermediate value follows by convex mixtures. For degenerate moment vectors the same assertion holds in the limit: mix any representing law with a small uniform measure, form the positive rules, take convergent subsequences of their nodes and weights, and apply the bounds to the similarly mixed comparison laws. The limiting rules retain the original moments and attain both extrema.

## Explicit first three levels

For d=1, interval [m_1,sqrt(m_1)].

For d=2, write a=(m_1−m_2)/(1−m_1), b=m_2/m_1, away from degenerate denominators. The exact interval is
```
 m_1/sqrt(b)  ≤ E sqrt Z ≤ (sqrt(a)+m_1)/(1+sqrt(a)).
```
Lower uses nodes 0,b; upper uses a,1. It is strictly sharper than the global D_2 allowance except at a maximizing moment vector.

For d=3, assuming variance nonzero, put
```
 A=(m_3−m_1 m_2)/(m_2−m_1²), B=A m_1−m_2,
 u,v=roots of z²−Az+B,  u<v,
 c=(m_2−m_3)/(m_1−m_2),
 w=(m_1−m_2)/(c(1−c)), w_1=m_1−wc.
```
The lower and upper are respectively w sqrt(c)+w_1 and [(v−m_1)sqrt(u)+(m_1−u)sqrt(v)]/(v−u). In a concrete uniform-[0,1] moment example, m_1=1/2,m_2=1/3,m_3=1/4, the exact d=2 interval is [0.6123724357,0.6830127019], d=3 is [0.6380711875,0.6738873387], and the actual value is 2/3. Three moments do not fix a law, but they sharply constrain its absolute-value observable.

Every finite quadrature law can be realized as squared posterior bias: split each atom z into equally likely ±sqrt z, let posterior bit bias be that signed value, and multiply its marginal sample weight by (1±θ) to define the two conditional laws. They normalize because the signed bias mean is zero. Thus the frontiers are sharp also in the ordinary probability model of two sample distributions, allowing real probabilities; no finite-bit exact simulation claim.

## Archive and peer bridges

- [October Pascal boundary Hausdorff moment mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e): counter-only Collatz flows correspond to positive price mixtures. The new endpoint rules reduce any such fixed moment ledger to finitely many exact extremal price atoms for the square-root observable, but a price mixture does not itself establish orbit descent.
- [Discrete Gaussian quadrature for apex Gram rank](https://github.com/eliottcassidy2000/math/commit/767413bd6c4e92084973f4bce4211d0d3920c4d4): an orthogonal-polynomial null direction determines potential occupied shells; exact discrete support can fail even when real atoms exist. Here the real continuous interval always admits extremal quadratures; demanding integer grid nodes is another constraint.
- [Positive Gaussian-ended RH sign quadrature](https://github.com/eliottcassidy2000/math/commit/e0df5d10e9931069104e2164b6d5c5d8f3221160): positive weighted samples can test an aggregate sign without reconstructing an entire carrier. Our Hermite one-sided bounds are an exact finite moment version with positivity and endpoint effect, not a transfer to RH.
- Peer global D_d moment frontier above supplies the minimax benchmark. Our conditional theorem is a distinct useful refinement, especially when concrete tournament score or prime-gap moment panels already lie far from worst-case moment vectors.

One must still obtain accurate, prime-specific moments and explain why the absolute-value bound controls an actual wall. Neither Gilbreath nor statistical-difference complexity is proved here.
