# Three terminals already break exact weighted-edge compilation

The [two-terminal interface law](https://github.com/eliottcassidy2000/math/blob/7a21104a54ef853ed4909b9de4b5ea2ade8ec353/research/mondrian-two-terminal-area-compilation-and-rational-lifts.md) and its [Schur/determinant version](https://github.com/eliottcassidy2000/math/blob/98605a7e42b3aef5274a7a4c1dbc364f6494d2db/research/mondrian-two-terminal-module-schur-and-area-jacobian.md) stop at two ports: they do not extend to full nonlinear response with three or more. Even a star with one internal seam has algebraic degree exactly one less than its number of terminals.

## Star theorem

Let the boundary seams have heights b_0,...,b_m. Use one edge from b_0 to an interior seam of height x, and one from x to each b_i for i≥1. Give the edges the same positive weight. On the positive interval b_0<x<min_(i≥1)b_i, the seam equation is
`Σ_(i=0)^m 1/(x−b_i)=0`.
It has exactly one solution there: the objective is strictly concave and tends to −∞ at the ends. Treat the first m distinct ports as fixed, and vary u=b_m. With P(X)=∏_(i=0)^(m−1)(X−b_i), the equation becomes
`u=x+P(x)/P'(x)`.
The rational map on the right has numerator xP'(x)+P(x) of degree m and denominator P'(x) of degree m−1. They are coprime since P has simple zeros. Therefore over the rational function field of u, the seam x has exact degree m. Explicitly numerator(X)−u denominator(X) is primitive linear in u over the polynomial ring in X, hence irreducible there and, by Gauss, irreducible over the fraction field in u. The boundary response at any single port determines x via its signed reciprocal edge current and hence itself has degree m.

In a graph with the m+1 boundary seams and no interior seams, every boundary current is a constant-weight sum of reciprocals of differences of port heights. This is rational as a function of u, even if its weights are arbitrary real constants. Thus no graph of just constant-area weighted edges between the ports reproduces the full nonlinear response of this star for m≥2. This does not prevent an exact weighted response graph for the *linearization at a fixed point*: that is the Schur complement of the grounded Hessian and its weights vary with the point.

## Exact three-port rational-grid gate

Specialize to b_0=0 and the two outgoing ports u,1 with 0<u<1. Then
`x = (u+1−sqrt(u²−u+1))/3`.
At u=1/2 the solution is (3−sqrt(3))/6, so no positive integer rescaling makes its heights integral. At u=5/8 one gets x=1/4. The rational specializations are exactly
`u=(1−2t)/(1−t²), x=(1−2t)/(3(1−t)), t rational, 0<t<1/2`.
Indeed, intersect the conic v²=u²−u+1 with the pencil v=1−t u through (0,1), using the positive root and taking only 0<u<1. This is exactly the Eisenstein norm square condition on the ratio of the two terminal gaps, not a test on either gap separately.

For an integer **height grid** write the ports as 0,a,N and the interior height as b. The exact relation is
`3b²−2(N+a)b+aN=0, 0<b<a<N`.
The first possible N is 8, uniquely at (a,b)=(5,2): enumerate 3≤N≤8, 2≤a<N, 1≤b<a in the displayed integer equation. This concerns height only, not the integral rectangle widths or whole-square feasibility. The star is a planar seam module and not a perfect Mondrian layout or a SAT gadget. The new effect is the algebraic dependence on *variable* boundary heights, not just a fixed irrational register.
