# Sharp Gaussian edge-sum correlation ceiling on regular trees

Circular pass 54, directory 000216. Source tree.tex obtains a cubic-tree bisection certificate via signs of Gaussian vertex averages and edge sums. We show the limit of that specific pair-correlation mechanism is optimal within the full radial Gaussian family.

Let T_d be the infinite d-regular tree, d>=3, independent standard Gaussians Z_u, and let X_v=sum_u g(dist(u,v)) Z_u for any nonzero finitely supported real radial kernel g. Normalize Var X_v=1. Write ρ_j=Cov(X_v,X_w) at distance j. Let A be the tree adjacency operator. Viewed as a vector g on the rooted tree,
```
ρ_1=<g,A g>/d,
ρ_2=(<g,A²g>-d)/(d(d-1)).
```
Because average over the d neighbors is A g/d; A² counts d two-step returns and one path to each distance-two vertex. Adjacent edge fields Y_uv=X_u+X_v and Y_vw=X_v+X_w have correlation
```
η=(1+2ρ_1+ρ_2)/(2+2ρ_1).
```
Substitute and factor the operator polynomial:
```
η= <g,(A+dI)(A+(d-2)I)g> / [2(d-1)<g,(A+dI)g>].
```
On the infinite tree ||A||<=2sqrt(d-1): orient the tree toward a fixed infinite end, giving each vertex one parent and d-1 children. Apply 2|ab|<=|a|²/sqrt(d-1)+sqrt(d-1)|b|² on each parent-child edge, then sum. Since d>2sqrt(d-1), A+dI is strictly positive. Thus η is a Rayleigh quotient of A+(d-2)I with positive reweighting, and
```
η <= (d-2+2sqrt(d-1))/(2(d-1)).
```
This bound is sharp as a supremum over finite radii: take the radial weights (d-1)^(-r/2) up to radius R. Their Rayleigh quotient approaches 2sqrt(d-1) (each nonzero shell contributes fixed norm mass and successive shell inner products contribute fixed edge mass; endpoints are O(1) of total O(R)). The positive operator 2sqrt(d-1)I-A is bounded, so its square expectation also tends to zero, hence the second adjacency moment converges to the square of the limit. The displayed η then tends to equality. No finite radius attains equality because a finite supported eigenvector at the upper spectral edge would violate the adjacency equation just outside its support.

For d=3 the exact ceiling is (1+2sqrt2)/4=0.95710678... . Pairwise sign disagreement of centered Gaussian fields is arccos(η)/π. Thus the source's majority certificate that charges at most one edge per nonmonochromatic incident triple and prices those triples by pairwise sign disagreement has sharp best asymptotic numerical bound 3 arccos((1+2sqrt2)/4)/(2π)≈0.1404 edges per vertex within this pairwise radial Gaussian mechanism. This is NOT a lower bound on actual cuts of the majority rule: cancellations or higher correlations can improve actual cut counts, and the source's nonlinear rule does improve its theorem.

Bonus finite radius: the largest possible vertex-pair correlation at radius R equals λ_max(J_R)/d where J_R is the (R+1)-dimensional radial tridiagonal Jacobi matrix with offdiagonals sqrt d at levels 0/1 and sqrt(d-1) thereafter, zero diagonal. The shell indicator basis normalized by shell cardinality gives exactly J_R; ordinary Rayleigh maximization proves the claim. The cubic bound is therefore not a numerical accident of the chosen decay weights.

Archive: dyadic Walsh balanced completion (same covered labels), chord-rank chromatic factors (marked edge classes), overfull repair connected certificates (local event charge vs aggregate). The source couples local rules to finite cubic graphs; this note isolates the exact spectral limit of one local Gaussian component and leaves the full bisection optimization to its separate higher-order rule.
