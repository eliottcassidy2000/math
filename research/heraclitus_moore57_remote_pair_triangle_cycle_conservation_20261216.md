# The 112-site Moore star has an exact pair-triangle conservation law

Conditional on a 112-site remote component in the 49-leaf star case of a degree-57 Moore graph. Use the [pair-register construction](https://github.com/eliottcassidy2000/math/blob/987e5571106cc0eef0144ef662f2029e8398b7f4/research/gauss-moore57-star-112-pair-register-forced-triangles.md). Write H for the internal 7-regular component; F is the 49-regular graph joining the two remote contacts reported by each exterior leaf. The remote fibers are eight blocks of size 14. Put c_j(H) for unoriented simple j-cycles in H and t(F) for triangles in F. Then
`t(F) + 5c₅(H) + 2c₆(H) = 32144.`
In particular the separate lower bound t(F)≥33 rules out any proposed unlabelled remote component with 5c₅+2c₆>32111, without choosing colors for the exterior perfect matchings. This is a test, not a disproof of the component.

## Exact scalar transfer and its limitation

The proven marked routing identity is H²+H+F=7I+J−D, with D the same-fiber matrix including its diagonal. On the fiber-constant space H=J₈−I and F=7(J₈−I); on the 104-dimensional orthogonal space W the operator F equals 7I−H²−H. If r,s solve X²+X+(z−7)=0, then
`χ_F(z)=(z−49)(z+7)^7 det_W(rI−H) det_W(sI−H).`
This is an exact transfer with the fiber quotient factored out, even without knowing the witness color of a pair. It differs from the [erased-row Fibonacci determinant](https://github.com/eliottcassidy2000/math/blob/427f0eebf5cc90e4268f0239173227ab7c4ce174/research/heraclitus_moore57_one_integer_recovers_two_row_matching_cycle_type_20261216.md): here each adjacency eigenvalue is folded together with its reflection −1−λ. Even all spectral evaluations of F retain only the multiset of reflected pairs, not the assignment of eigenvalues to sides of the fold, and cannot assign edge colors. This algebraic loss does not assert a collision between two actual Moore completions.

## Derive the conservation law

Let f(X)=7−X−X². Its cube has coefficient vector (343,−147,−126,41,18,−3,−1). The constant-fiber eigenvalues for f(H) are −49 and seven copies of 7, whereas for F they are 49 and seven copies of −7. So tr F³ is tr(f(H)³)+2·49³−14·7³.

Because H is simple and girth at least five, its first seven power traces starting at power zero are
`112, 0, 784, 0, 10192, 10c₅(H), 160720+12c₆(H).`
Through length six the nonsimple closed walks are those whose reduction by backtracks is empty. The length-four count per vertex is 7(2·7−1). For length six the five Dyck return patterns give, for general degree d, d³+2d²(d−1)+2d(d−1)². A nonempty reduced closed length-six walk must be a simple hexagon; a five-cycle plus cancelling edges would need at least seven steps, and triangles and squares are absent. Each pentagon/hexagon contributes two orientations and as many starting vertices as its length. Substitution gives
`tr F³ = 192864 − 30c₅(H) − 12c₆(H).`
Divide by six.

The calculation uses a literal adjacency trace, not a proposed color reconstruction or a claim about the sign support's realizability. It makes the extent to which an unlabelled scalar helps the 112-site pair register precise.
