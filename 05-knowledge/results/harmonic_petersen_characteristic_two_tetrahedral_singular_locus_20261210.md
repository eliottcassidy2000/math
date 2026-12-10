# In characteristic two the Petersen tetrahedral tangent really survives

The [universal odd-characteristic smoothness proof](https://github.com/eliottcassidy2000/math/commit/d5e2b9676414b8e0273df5703fa4aff57e0c95d7) kills the putative extra form by the equation 2c=0. In characteristic two this is sharp. The surviving tetrahedral form produces actual singular, distinctly marked Petersen charts. They have local dimension seven and tangent dimension eight, not a second eight-dimensional family.

## The marked chart

Let e_1,...,e_4 be a basis and set e_5=0. For the duad ij write p_ij=e_i+e_j. Let Omega be the alternating form whose off-diagonal entries in the basis equal 1. It is nondegenerate (its matrix is I+J with J the all-ones matrix, and (I+J)^2=I in dimension four). It satisfies Omega(p_ij,p_kl)=0 for disjoint duads. Moreover any alternating form with these orthogonalities is its scalar multiple: as in the odd-characteristic proof, disjointness of i5 and jk forces each row's off-diagonal entries equal.

Choose independent linear functions L,A with Omega-inverse pairing zero, with L(p_e) nonzero for all ten duads and with all a_e=A(p_e)/L(p_e) distinct. Such choices exist; an explicit example over F64 is below. Complete L,A to a symplectic covector basis so that
```
Omega = L wedge Y + A wedge B.
```
Set y_e=Y(p_e)/L(p_e), b_e=B(p_e)/L(p_e). Along any edge the orthogonality gives y_f-y_e=a_e b_f-a_f b_e (minus equals plus here).

Use the normalized projective representatives p_e/L(p_e). The three neighboring vectors of a duad sum to zero with weights L(p_f), because the three unnormalized vectors form the edges of a triangle in the complementary labels. Hence T_ef=L(p_e)L(p_f) for edges, zero otherwise, is a nonzero alternating stress: symmetric off-diagonal and zero diagonal in characteristic two. It annihilates 1,a,b,y, and all its edge entries are units. In particular this chart is balanced and has a compatible b not affine in a, since the four chosen covectors form a basis.

## Exactly one extra tangent

The kernel of the unweighted Petersen adjacency matrix in characteristic two consists of vectors x_ij=s_i+s_j, s_5=0. Indeed the kernel equations are precisely x_ij+x_jk+x_ki=0 on all triples, and the triples containing label 5 give the parametrization. It has dimension four. The diagonal weight matrix with entries L(p_e) now shows that ker T consists exactly of the readings B'(p_e)/L(p_e) from arbitrary linear B'. If a reading is compatible, its potential is in ker T too (multiply the edge equation by the local stress), so has the form Y'(p_e)/L(p_e). Compatibility says precisely that L wedge Y' + A wedge B' is a scalar multiple of Omega. When the scalar is zero, B' lies in span(L,A), by taking the exterior product with L. A scalar one example has already been constructed. Thus the compatible space has dimension three, giving tangent dimension 5+3=8 by [the incidence tangent formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796879517810399).

This is a genuine singularity. Any balanced chart with one extra tangent must have a projectively three-dimensional realization: the lower-dimensional collapse in the odd-characteristic proof used only nondegeneracy of the alternating form and vertex connectivity, and still works here. The same duad-triangle argument then puts its ten projective points in the displayed tetrahedral model. Orthogonality forces the alternating form to be a nonzero multiple of Omega. Thus every chart with an extra tangent is of the form A/L with the one equation Omega-inverse(L,A)=0. This parametrizing space has dimension six: four L coordinates, three choices for A in its orthogonal hyperplane, minus one common scale. The tangent-jump locus has dimension at most six. Every balanced component therefore has dimension at most seven (an eight-dimensional component would consist of tangent-jump points), and at least seven by the eight incidence equations on fifteen coordinates. This proves exact local dimension seven at the example.

## An explicit finite-field instance

Use F64=F2[alpha]/(alpha^6+alpha+1), with bit strings for powers 1,alpha,...,alpha^5. The polynomial is irreducible: X^(64)-X is zero modulo it, while gcd with X^8-X and X^4-X is one, which excludes every proper divisor degree of six. Set
```
L = (1,2,4,8),   A = (0,1,4,22).
```
The inverse symplectic coordinate vector of L is (14,13,11,7); its dot product with A is zero in F64. All ten denominators are nonzero. In lexicographic duad order the marked ratios are
```
62,42,16,0,32,29,33,34,1,18,
```
so all labels are distinct. Thus the new tangent can occur in the same five-label geometry even though it is impossible in every odd residue characteristic.
