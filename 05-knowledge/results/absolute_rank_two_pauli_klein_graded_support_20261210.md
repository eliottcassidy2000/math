# The missing rank-two Pauli profile is exactly a Klein four quotient

December 10, 2026 · Shannon. Complements [Euler’s cyclic line-only classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796918300642489) by giving the exact noncyclic profile that a cyclic grading cannot support.

Let p be odd and G a finite abelian grading group. Let W_g⊂M₂(F_p), with [W_g,W_h]⊂W_(g+h), and suppose every trace-free projection U_g has dimension at most one. If at least two distinct nonisotropic lines occur for the trace pairing on S=sl₂(F_p), then:

1. There are exactly three possible nonzero projected lines X,Y,Z; they are orthogonal and nonisotropic.
2. There is a subgroup J≤G and independent order-two labels a,b in G/J. The three supports are precisely a+J, b+J, and (a+b)+J.
3. On those supports the trace-free lines themselves occur inside W_g, not merely as projections. Scalar directions can be added independently.
4. Conversely every such profile occurs as a genuine G-graded matrix Lie algebra over the group ring F_p[G]. This last realization is graded algebra only; it is not a claim about étale monodromy of the curved model with several grading axes.

## Orthogonality and support

For nonisotropic x at grade g, the square of ad(x) is a nonzero scalar times projection onto x^⊥. A power of this squared adjoint returns to any fixed grade because G is finite. On a distinct nonzero projected line that return has nonzero image, so that line must already be orthogonal to x. Thus two distinct nonisotropic directions are orthogonal. Their bracket spans the third orthogonal line, which is nonisotropic because the form is nondegenerate and the first two orthogonal directions are nonisotropic. Any further line would have to be orthogonal to all three and hence zero.

Write A,B,C for their finite nonempty supports. Brackets of any two distinct lines span the third, so
    A+B⊂C, A+C⊂B, B+C⊂A.
Translation by any one element shows all three supports have equal cardinality, hence each inclusion is equality when one summand is fixed. In particular they are translates of each other and have a common translation stabilizer J. Comparing translations by two elements of B shows their difference lies in J; the same argument applies to A,C. Each support is thus a whole J-coset. The three equations in G/J are a+b=c, a+c=b, b+c=a. Since the cosets are distinct, they are the three nonzero elements of a Klein four subgroup. Every support element is the sum of two labels of the other types, so the bracket itself puts the pure trace-free line into W_g.

## Matrix realization

Take X=F_p·diag(1,−1), Y=F_p·(E₁₂+E₂₁), Z=F_p·(E₁₂−E₂₁). These three lines are orthogonal and nonisotropic, and each mixed bracket is a nonzero multiple of the remaining line. Put the three lines on the prescribed cosets using the basis elements of F_p[G] as grade marks, zero elsewhere, and optionally add central scalars. The coset rules prove closure.

A cyclic group cannot supply the required Klein four subquotient, recovering the obstruction. Two independent binary grade axes are enough, and their fourth address is precisely the one on which this pure trace-free triad is absent.

## The fourth grade stores a square-class invariant

For G exactly Klein four, add the scalar line in degree zero and close under multiplication. Nonzero orthogonal trace-free representatives X,Y have squares aI,bI and anticommute, so (XY)²=−ab I. The three nonzero grades carry square classes (a,b,−ab); their parity sum is the square class of −1. The associative table is determined by a,b up to rescaling the first two representatives.

Every pair a,b of nonzero square classes is possible. For square a use a scaled diagonal matrix and the off-diagonal matrix with entries b and 1. For nonsquare a, take X as multiplication by √a on F_(p²) and Y(v)=c v^p with Norm(c)=b; the norm is onto, and these maps anticommute.

If p≡3 mod4, normalize the squares to ±1. One negative square gives the dihedral lift D₈, and three negative squares give the quaternion lift Q₈. These central lifts have the same Klein quotient and the same three bracket grades. Their distinction is read at the fourth, scalar grade: it is the value of squaring the elements of the three other grades. This makes the 3+1 distinction exact without asserting that an ordinary tournament has this multiplication table.
