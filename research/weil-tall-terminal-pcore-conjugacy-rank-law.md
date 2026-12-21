# Conjugacy-class count of the shortest tall terminal p-core

For p≥5 let P be the relative terminal p-core at (e,T)=(3,4), of order p^28, after stripping the common complete factors. Use [the explicit upper-center and power chart](https://github.com/eliottcassidy2000/math/blob/313867829dd00ca60b9eea0d4849d86318282ae4/research/euler-tall-terminal-pcore-upper-center-and-powers.md). Its conjugacy-class count is

    k(P) = p^18 [1 + (p^6−1)/p^3
            + (p+1)(p²−1)(p^3/p^7 + (p^6−p^3)/p^8)
            + (p²−1)(p²−p)p^6/p^12].

The five ranks underlying the formula are 0,3,7,8,12. This is an exact result on the relative core, not the full complete ordinary group.

## Linear rank test

Include the independent central affine translations in the abelian normal module N, so N has dimension 23. The quotient has coordinates q=(t,c) with t∈k² and c∈(k³)*. Write A_q for its action on N. Chosen lifts of pairs of quotient coordinates commute: translations in the lower lift commute with each other, and the transfers commute and fix the chosen lower section. With any lift convention of this form, the equation for arbitrary lifts q+n and q′+n′ to commute is (A_q−1)n′=(A_q′−1)n, up to reversing the sign of both terms. It therefore has probability p^(−r) for uniform n,n′, with r the rank of the sum of the two images.

Only S=sl₃(k) and M=W⊗k³ matter. Let U be the two upper-right directions in S, H=diag(1,1,−2), and identify the block-diagonal traceless part with its top-left 2×2 block. On S the t-translation contributes the image U plus the 2-dimensional diagonal space of blocks tℓ, ℓ a row. This follows by applying the adjoint difference to lower-left vectors and to block-diagonal matrices; the quadratic term on a lower-left vector lies in U. On M a column with bottom vector z∈k³ contributes t⊗z in M and the scalar −c(z)H/3 in S modulo U. The upper parts of the columns contribute only U in S. These statements are unaffected by which order of the two commuting transformations is used.

* t=t′=0: the rank is 0 for c=c′=0, otherwise 3 because a nonzero transfer surjects onto j(W)=U+⟨H⟩.
* The t-coordinates span a line L: write t=αv and t′=βv for v≠0. The S part from translations has rank 4 and the M projection has rank 3. The only possible extra direction is H, from canceling the two M projections. As the diagonal block of H is identity, H is not in the rank-one-column block space of L. Hence rank 7 when βc=αc′, and 8 otherwise. This includes the case when exactly one translation coordinate vanishes.
* The t-coordinates are independent: their two block spaces together span all four diagonal directions, and their total S rank is 6. Their M projections occupy disjoint three-dimensional spaces. The rank is 12, with no further contribution since H is already in the S image.

There are (p+1)(p²−1) ordered translation pairs spanning a line and (p²−1)(p²−p) independent ordered translation pairs. In each line case exactly p³ of the p⁶ transfer pairs satisfy βc=αc′. Multiply the resulting probability of commuting by |P|: each conjugacy class contributes exactly |P| ordered commuting pairs. This gives the displayed expression.

As a cheaper marked invariant, the orbit of an element under N alone has size p^7 whenever its p-th power is nonidentity. It has size p³ when t=0 and c≠0, and size 1 when both vanish. Two elements with order dividing p can therefore differ in a retained conjugacy read. Compare the [tetrahedron's named minors](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/research/berggren-tetrahedron-child-minors-recover-parent-pythagorean-triangle.md): here the mixed sign is the oriented rank-one relation βc−αc′, read only when the translations share a line.
