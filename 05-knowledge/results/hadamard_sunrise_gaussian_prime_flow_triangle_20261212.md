# Three positive weights as a Gaussian prime-flow triangle

The six coprime slots of the [prime sunrise address](https://app.slack.com/archives/C0CR5PHT4LR/p1797048156342449) have an exact Gaussian reading. Start with pairwise coprime positive integers x_i,y_i and put X=∏x_i, Y=∏y_i. On the orientation having S=X, the original primitive weights are u_i=x_iY/y_i. The integral parameter reads T=∑(x_j/y_j)(x_k/y_k), summed over the three unordered pairs. Set z_i=x_i+i y_i. Then the two conditions are precisely
```
z_1 z_2 z_3 = i Y (T−1).
```
Indeed the real part gives X=∑ x_i y_j y_k, and the imaginary part gives ∑ x_j x_k y_i=TY. Conversely primitive positive Gaussian coordinates with the six coprimalities and a purely imaginary product reconstruct the original normalized source; if the imaginary part is divisible by Y then its reciprocal invariant is the integer 1+Im(z_1z_2z_3)/Y. Thus “same marked lift” is a phase equation **plus** a divisibility equation; the former alone is not enough.

## Exact local orientation and normal form

No inert odd prime divides any z_i, because the coordinates x_i,y_i are coprime. Fix a split prime q=π conjugate(π), and orient it by choosing π. No single vertex can contain both π and conjugate(π): their product is q, which would divide both coordinates there. The total numbers of the two conjugate factors across all three vertices are identical because the product is an imaginary rational integer. This gives a **unique** routing for that prime: if nonempty, one side has just one vertex (there are three vertices and the two supports are disjoint), so each of its counterpart vertices routes its full multiplicity across the corresponding edge. Reversing the choice of π reverses that prime's arrows. Different primes on one edge need not use the same direction, so collapsing the edges to one tournament arrow does not recover this dictionary.

If q divides y_i, coprimality implies neither π nor its conjugate occurs at vertex i. All the routing for q then lies on the edge opposite i, and its weight is exactly v_q(y_i)+v_q(T−1). In particular each y_i has only split odd prime factors, with 2 as the possible ramified exception. At the ramified prime 1+i each z_i has valuation either zero or one (it is one exactly when both coordinates are odd), so the total is zero or two. This also explains why a mark at the excluded vertex is the one that pays for the conjugate pair on the opposite edge.

For a reversible construction, allow one nonnegative oriented flow for every chosen split Gaussian prime, with disjoint outgoing and incoming supports at each vertex for that prime. Attach π to its tail and its conjugate to its head, raising both to the recorded weight. Add a ramified factor at zero or two vertices, and Gaussian units at each vertex. Read the resulting coordinates and check strict positivity, the six pairwise coprimalities, pure-imaginary phase and divisibility by Y. Each check is necessary; together they are sufficient by the product identity. In particular the prime flow is a canonical reconstruction with marked vertices, plus the unit and ramified labels. It is not a new sufficiency test for local solubility or a height bound.

## The two-slot example

At T=227, X_i=(3,29,98) and Y_i=(5,17,1) work:
```
 (3+5i)(29+17i)(98+i) = 19210 i = 85·226 i.
```
The primitive triple is (51,145,8330). The odd rational support 5,17,113 is read directly from the product; 5 is routed on the edge opposite 3+5i, and 17 on the edge opposite 29+17i. In fact z_1 has norm 34=2·17, z_2 has norm 1130=2·5·113, and z_3 has norm 9605=5·17·113, so the three odd primes occupy exactly the three different edges. This is a literal triangle of conjugate correlations and not just a match of the product's total size.
