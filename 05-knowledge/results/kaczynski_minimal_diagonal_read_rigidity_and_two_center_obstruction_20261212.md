# Saturated field-line stencils are rigid

Extend [Hadamard's 14–15 bracket for six pair parameters](https://github.com/eliottcassidy2000/math/blob/cb1f9dcaf4d114b0dee0fc192ad780092c0dd1aa/05-knowledge/results/hadamard_saturated_pfaffian_axis_gluing_20261212.md). Two structural facts narrow how a fourteen-chart construction could work:

1. For q−1 multiaffine coordinates over F_q, **every** minimum q-chart stencil extracting the top coefficient is an affine line with nonzero slope in each coordinate. There is no hidden nonlinear minimum diagonal.
2. In the saturated-head-line template, all q omitted zero-head readings carry nonzero weights. Over F4, **at least three center charts** are needed to replace them, even allowing arbitrary off-diagonal center values. So the 15-chart construction is optimal within that template. This does not settle the unrestricted 14–15 bracket.

## Why q minimum readings force a line

Let the q rows carry nonzero stencil weights and coordinate functions f_i. Every f_i is a permutation of the field: if a value occurs twice, multiplying by the monic factor vanishing at that value leaves at most q−2 evaluations, below the q−1 needed on the remaining q−2 coordinates.

For J a set of j coordinates let E_J⊆F_q^q span the values of all squarefree products of those coordinates. Its dimension is at least j+1. In fact the successive prefix products in any ordering of J are linearly independent: in a nonzero proposed relation multiply by the complementary monomial to the largest prefix occurring, and apply the top-coefficient stencil; it kills all shorter products and keeps that largest coefficient. The weighted pairing E_J×E_(J^c) has rank one, since it pairs the two full monomials to one and annihilates all other monomial pairs. The ambient weighted dot product is nonsingular, so dim E_J+dim E_(J^c)≤q+1. The lower bounds sum to q+1, hence equality and dim E_J=j+1 for every J.

In particular for any pair f,g, span(1,f,g,fg) has dimension three. If 1,f,g are independent, then fg=a+bf+cg. Hence (f+c)(g+b)=a+bc. At the row f=c the right side vanishes; at every other row it forces g=b, incompatible with g being a permutation for q≥3. So g is affine in f with nonzero slope. This holds for every coordinate, proving the affine-line characterization.

## Two arbitrary center points cannot reproduce four weighted diagonal colors

After affine coordinate changes, take the saturated tail line to consist of (t,t,t) for t in F4. The center functional therefore has all four nonzero diagonal weights w_t, with moments mu_j=sum_t w_t t^j, j=0,1,2,3. These four moments determine the four w_t by the Vandermonde matrix.

Suppose it had a two-center representation alpha eval_x + beta eval_y with alpha,beta nonzero. Equality of the first moments holds in all three coordinates, and equality of the three pair moments also holds.

* If alpha+beta is nonzero, center all variables by the common mean m=mu_1/(alpha+beta). The two centered vectors satisfy y_i=(alpha/beta)x_i. The equal centered pair moments force the three products x_i x_j to be equal, because their common scalar coefficient alpha+(alpha²/beta) is nonzero. If the pair product is nonzero, all x_i are equal and both points were diagonal. If it is zero, at most one centered coordinate is nonzero; every centered moment except the constant vanishes, making the functional a single diagonal evaluation at m.
* If alpha+beta is zero, the first-moment equality gives y_i=x_i+u for one common u. If u=0 the whole functional is zero. Otherwise equal pair moments give alpha[u(x_i+x_j)+u²] equal for every pair, forcing all x_i equal and again both points diagonal.

In every case at most two diagonal colors would carry the functional, contradicting the uniqueness of the four nonzero diagonal weights. One center chart is also impossible by the same first-moment argument. The three physical axis charts in Hadamard's construction attain the bound. The argument concerns the saturated-line gluing architecture; an unrestricted 14-chart stencil need not split into head lines and a center, and is not ruled out here.
