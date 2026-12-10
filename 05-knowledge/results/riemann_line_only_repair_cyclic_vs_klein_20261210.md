# Line-only rank-two profiles: precisely the cyclic and Klein support patterns

Let G be a finite abelian grade group, let p be odd, and let W_i⊂M₂(F_p) satisfy [W_i,W_j]⊂W_(i+j). Define U_i to be the trace-free projection of W_i. Suppose dim U_i≤1 at every grade and the U_i collectively span sl₂(F_p). This is the branch not covered by the [plane saturation test](https://github.com/eliottcassidy2000/math/commit/3aaf4136e4d8cd0cbb6b03f42b28a823170d468f).

There are exactly two types. The scalar line may be present independently at any grade in either type.

1. **Split Cartan:** the supports of H,E,F in a split matrix basis are J, a+J, −a+J, respectively, where J≤G and a mod J has order at least three.
2. **Orthogonal triple:** three mutually trace-orthogonal nonisotropic lines have supports a+J, b+J, a+b+J, respectively, where J≤G and the images of a,b generate a Klein four subgroup in G/J. In particular this branch is impossible for cyclic G, but it occurs for G itself the Klein four group.

These are exact graded bracket classifications. Only the cyclic split-Cartan branch is asserted here for a one-valuation curved-model repair filtration.

## The three possible directions

If X is nonisotropic for the trace pairing on S=sl₂(F_p), then X is semisimple with distinct eigenvalues over an algebraic closure. Thus ad X kills the X line and is invertible on X^⊥. A nonisotropic line at grade g and any different projected line at grade i must be trace-orthogonal: repeated commutation by X gives a nonzero vector in X^⊥ after any positive number of steps, and a number of steps divisible by the order of g returns it to the same one-dimensional U_i.

At least one nonisotropic line occurs. Otherwise, two distinct isotropic lines have nonzero inner product (a nondegenerate form in dimension three has no totally isotropic plane). Their span is then a nondegenerate plane, and their bracket gives a nonisotropic line perpendicular to it. This contradicts the assumption that all observed lines are isotropic.

If there are two distinct nonisotropic lines, they are perpendicular and their bracket is the third perpendicular nonisotropic line. No fourth line can occur, as it would have to be perpendicular to all three. If there is just one nonisotropic line, the spanning assumption requires two isotropic lines perpendicular to it. An isotropic line is represented by a nilpotent, which can be conjugated to E. Perpendicularity to E makes the semisimple matrix upper triangular, so it is split. In a diagonal basis its perpendicular plane is spanned by E,F and the only isotropic lines there are the two root lines. This gives the two stated possibilities for the directions.

## The support equations

For the split case, let T,P,N be the nonempty supports of the Cartan and the two root lines. Brackets impose T+P⊆P, T+N⊆N, P+N⊆T. Finiteness makes P,N invariant under every translation from T and hence under J=⟨T⟩. Since P+N⊆T⊆J, each of P,N lies in one J-coset, and these cosets are opposite. They each fill their own coset by invariance. Their sum is all of J, so T=J. The cosets are distinct from each other and the Cartan grade precisely when a mod J has order at least three.

For the orthogonal triple let A,B,C be the nonempty grade supports. The bracket relations give A+B⊆C, B+C⊆A, C+A⊆B. Fix any a∈A. Translation by a embeds B into C and C into B, so both inclusions are equalities. Using b∈B or c∈C the same way shows that all three supports are translates and have the same translation stabilizer J. Any two choices of a shift B onto the same C, so their difference belongs to J. Thus A is a single J-coset, and the same holds for B,C. In the quotient the relations are a+b=c, b+c=a and c+a=b. They make a,b,c pairwise distinct nonzero elements of order two, exactly the three nonzero elements in a Klein four subgroup.

In both types every supported line is the bracket of two supported directions at appropriate grades, so W_i contains that direction purely, not just its projection. Scalar marks are independent because they commute with everything. The given supports and the displayed bracket tables also prove sufficiency. As an abstract example the lines H,E+F,E−F give the orthogonal triple with G the Klein four group.

For the cyclic case with pure ramification π^e=p and J the multiples of d, set K'=Q_p(π^d). The Q_p-Lie algebra K'H+π^aK'E+π^(−a)K'F, with any chosen scalar grade lines added independently, realizes the split-Cartan pattern after passage to a deep exponential subgroup as in the curved model. This also gives noncentral support that is not itself a subgroup: for e=5 and a=1 with J={0}, the support is {0,1,4}.
