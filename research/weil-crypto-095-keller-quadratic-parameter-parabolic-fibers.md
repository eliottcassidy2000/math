# Quadratic-parameter Keller maps with fixed top direction are automorphisms

Ordered session 095. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000095-quantum-collisions-need-memory/README.md). Independent planar algebra.

**Theorem.** Over C, suppose G_t=id+t A+t² B is Keller for every t and B has a fixed output direction. Then G_t is a polynomial automorphism for every t. This is not the general planar Jacobian conjecture. Applied to five-layer rank-three charts it closes 138 more named cases, eliminating 72 complete charts.

## Proof: constant curvature of generic fibers in affine x coordinate

After linear conjugacy write A=(p,a), B=(0,b), polynomials in x,y. Expanding the determinant in t yields exactly

p_x+a_y=0,
b_y=p_x²+p_y a_x,
p_x b_y−p_y b_x=0.

If p_y=0 the first coordinate is x+t p(x). The Keller identity implies its x-derivative is a unit in C[t,x,y], hence p_x=0, so G_t is triangular and invertible.

Now p_y≠0. In the rational function field set r=b_y/p_y. The third equation means db=r dp. Exterior differentiation gives dr∧dp=0, so dr=s dp where s=r_y/p_y. Again ds∧dp=0. Thus s is constant on each generic irreducible component of a p-fiber. On its function field the derivation δ=d/dx with p held constant obeys δx=1, δy=−p_x/p_y. Mixed partial equality of a, using a_y=−p_x and a_x=r−p_x²/p_y, gives

r_y = −p_xx + 2p_x p_xy/p_y − p_x² p_yy/p_y²,

hence δ²y=r_y/p_y=s. Since δs=0, integration on that algebraic curve gives y=(s/2)x²+μ x+ν with constants μ,ν (the kernel of a nonzero derivation on a curve's characteristic-zero function field over C is C). A generic component is therefore the entire graph of a quadratic polynomial in x, as it is a closed irreducible curve.

Components from distinct values of p cannot intersect. Two graphs of quadratic polynomials over C are disjoint only if their difference is a nonzero constant. Comparing distinct generic fibers proves the coefficients α=s/2 and β=μ are the same on all generic components; any two components even from the same value can be compared to one from a different value. Thus p=f(h) where h=y−αx²−βx. Indeed in the polynomial coordinates x,h, p is independent of x on a dense union of such fibers. Similarly b=g(h) since db∧dp=0.

Integrating a_y=−p_x yields a=(2αx+β) f(h)+c(x). Substitution in the determinant condition gives

g'(h)=f'(h)(2α f(h)+c'(x)).

Since f is nonconstant, c'(x)=γ is constant, c(x)=γ x+η and g(h)=α f(h)²+γ f(h)+ζ. Therefore in the polynomial coordinates (x,h), G_t is exactly the two-shear composition

X=x+t f(h),
H=h+tγ X+tη+t²ζ.

Both are polynomial elementary maps with explicit reverse substitutions. Conjugating back proves the theorem.

The key is that the generic fibers are not just curves of equal curvature: their graph direction makes different fibers' disjointness force a *single* parabolic coordinate, including affine lines when α=0.

## Ternary grading on sparse Keller maps

Suppose weights w_i∈{0,1,2}, all three occurring, preserve the weights of the nonzero terms in every determinant degree bucket. Then F_t=F₀+t V+t² W remains Keller for every t. If F₀ is invertible and all layers of weight 2 have the same fixed output direction, after right composition by F₀⁻¹ the theorem applies. For five layers F₀ has at most four, hence is invertible from earlier closure.

Starting with the 536 unresolved named cases of session 094, retain its exact directional flags and zero terms. Test all 3^5 weights; require each of 0,1,2 to occur and every weight-2 layer to have the VERTICAL flag. Check equality of weight sums only in surviving collision buckets.

| highest horizontal j | additional closed | still unresolved |
|---:|---:|---:|
|2|11|15|
|3|55|75|
|4|72|308|
|total|138|398|

72 complete additional charts close; **314 rank-three charts** remain, accounting for 398 named cases. 119 of the new cases have a successful grading with one weight-2 layer; 19 require two. Exact execution: enumerate integer ternary vectors, verify dot products against remaining expression groups from 094; all tests are small integer equalities. Remaining charts are necessary degree patterns, not counterexamples.

## Connections

This makes the abstract triangle→tetrahedron operation extension concrete: linear grading gives one shear, quadratic grading gives an actual hidden parabolic coordinate and two shears. The past Nemenyi isothermal curve theme and the 1/8 wedge distinguish local second derivative from a global common coordinate; disjoint complex fibers supply the missing rigidity. Rule90 and Ferrers cell peeling uncover the admissible grading. The peer's named shore compression in conference matrices inspired retaining the top output direction rather than merely the number of nonzero terms.
