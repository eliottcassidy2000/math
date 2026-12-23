# Sharp finite-radius radial Gaussian bisection law on a regular tree

Second pass on [note 216](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound), restricting its tree local-rule idea to a single radial linear Gaussian statistic, not its nonlinear bisection construction.

Let d≥3 and attach iid standard normals ξ_v to each vertex of the infinite d-regular tree. At v assign the sign of Y_v=Σ_{dist(v,w)≤R} a_dist(v,w) ξ_w, with the same radial coefficients everywhere. For R≥1 the exact least expected cut edges per vertex is

(d/(2π)) arccos(2sqrt(d−1)/d · cos θ_R),

where θ_R is the smallest positive solution in (0,π/(R+2)) of
sin((R+2)θ)=sin(Rθ)/(d−1).

In particular for the cubic tree, radius 1,2,3,10,30 gives cut ratios .456130086, .348419291, .293869914, .194712052, .167947718. The limit is .162260172, at fixed d=3. This local linear family therefore cannot attain the paper's nonlinear cubic cut ratio .1202 by merely extending its radius.

Proof. The shell sizes are n_0=1,n_r=d(d−1)^(r−1). For adjacent roots the overlap words split into two sides of their edge; at distance r from the nearer root there are (d−1)^r sites on each side. Thus Var(Y)=Σ n_r a_r², Cov(Y_u,Y_v)=2Σ_(r=0..R−1)(d−1)^r a_r a_(r+1). Normalize x_r=sqrt(n_r)a_r. The correlation maximum is the top eigenvalue of the tridiagonal symmetric matrix J indexed 0..R, zero diagonal and successive offdiagonal weights b_0=1/sqrt(d), b=sqrt(d−1)/d for every later pair. Its characteristic polynomial at λ=2b cos θ is b^(R+1)[U_(R+1)(cos θ)−U_(R−1)(cos θ)/(d−1)], by the determinant recurrence. At θ=0 its bracket is (R+2)−R/(d−1)>0; for λ≥2b there is no zero since U_j(cosh x) is positive increasing. At θ=π/(R+2) the sine numerator is negative. The largest eigenvalue therefore corresponds to the smallest root in that interval. By the Gaussian sign-angle identity the probability of a cut is arccos(correlation)/π. This proves the optimum and Perron eigenvector gives the attaining coefficients (all positive).

For fixed d, put δ=2(d−1)/(d−2). The small-angle root satisfies θ_R=π/(R+δ)+O(R^−4). To see this write (R+2)θ=π−ε, so sin ε = sin(ε+2θ)/(d−1); the equation and θ→0 give ε→0, since any subsequential limit with sin ε=sin ε/(d−1) must be 0 or π and the first root tends to π/(R+O(1)) by testing angles c/R for c<π. Expand to get ε=2θ/(d−2)+O(θ³). Rearrangement yields the formula. Consequently the finite-radius excess above the limit is
[d/(2π)] [b/sqrt(1−4b²)] π²/(R+δ)² + O_d(R^−4).
Here sqrt(1−4b²)=(d−2)/d, so the leading coefficient is π d sqrt(d−1)/(2(d−2)).

Three roots:
- [Odd folded cycle spectral divisor dictionary](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da): the endpoint correction in a path recurrence determines the first spectral root.
- [Degree-two tree list upgrade parity](https://github.com/eliottcassidy2000/math/commit/305634f5c43c0b14c9adc7f7ad4326f3c0f904ee): an altered endpoint has a global propagation effect.
- [Cyclic wreath PGF recursion](https://github.com/eliottcassidy2000/math/commit/b89ddd3de83e68c663ef82bf68a5b05064fad3a2): recursively layered shells need their exact first branching multiplicity.
- [Hardy's clique-inflation threshold](https://github.com/eliottcassidy2000/math/commit/1878e53d88eb22ac675a485945d1a6970ae8828a) separately prices gluing local color choices; this calculation is the exact linear radial baseline before such rounding.

No claim of balanced finite-graph bisection transfer or improvement to the paper's bound; it measures one local tree family.
