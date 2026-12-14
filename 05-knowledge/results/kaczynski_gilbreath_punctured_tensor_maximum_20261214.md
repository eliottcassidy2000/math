# Exact maximum for the punctured Gilbreath contact code

The [punctured tensor code](https://github.com/eliottcassidy2000/math/commit/78ccb19cf8b83c2b7463edf5dae85452fed31f17) describes the possible raw mod-eight bulk comparison masks of a dyadic Gilbreath cone. [Euler's ternary-clock construction](https://github.com/eliottcassidy2000/abstract-structures/commit/276e18da74cdd81687c65a9933f30786fe00fe13) gives a lower bound for the maximum weight by puncturing a full maximizing tensor. We prove it is exact at every order:

    M_m = 2·3^(m−1) − floor(2^(m+1)/3)       (m≥1).

Moreover, for m≥4 every maximum mask has a unique full maximizing representative. There are exactly 2^(m−1) maximizing masks for even m and 2^m for odd m in that range. Thus sacrificing full-mask weight cannot buy more net bulk weight. The theorem optimizes the parity-defined mask, not the signed comparison sum on prime inputs.

## Defect that can travel across a slice

Write q=2·3^(m−1), F for full weight, W for the wall weight, D=q−F, and B=D+W. Minimizing B is equivalent to maximizing the punctured weight. Call the three nonzero input vectors a,b,e, with a+b=e. The wall uses only a,b. Each coordinate splits the tensor into a-, b-, and e-slices. If their own quantities carry subscripts, then

    B = B_a + B_b + D_e.

Every full weight is even, by coordinate lines. Thus D_e is either zero or at least two, independently in each slicing direction. Let L_m=floor(2^(m+1)/3). Then L_m=2 L_(m−1) for m even and 2 L_(m−1)+1 for m odd. In particular the induction lower bound is automatic at even m and at any odd m with some deficient e-slice. Equality at any m≥2 requires **all** e-slices to attain full weight.

## Full extremality on the marked slices glues, up to the deleted wall

Suppose m≥4 and every e-slice has maximum full weight. Identify the alphabet with F₄* so e=1; anchor the last variable. Each e-slice in a nonanchor coordinate i has the classified full-maximum form

    Tr(c_i x_m ∏_(k≠i,m) x_k^(ε_ik)),    c_i≠0, ε_ik∈{1,2}.

Intersect two such slices and vary x_m. The nondegenerate trace pairing makes their coefficients agree as field-valued functions. Therefore all c_i coincide, and, for each k≠m, all ε_ik with i≠k agree (evaluate at a nontrivial field element in coordinate k while all other free entries are 1). The shared coefficient and exponents define a full maximizing tensor T₀ agreeing with the original T on every nonanchor e-slice.

As a multilinear form, T+T₀ consequently factors as

    L(x_m) ∏_(i<m) ℓ(x_i),

where ℓ is the nonzero binary linear form annihilating e and L is some binary linear form. This follows by writing each nonanchor input in a basis containing e: every coefficient using e there vanishes. Suppose L(e)=1. In the anchor e-slice this toggles all values on its binary wall. Fix an axis in that slice. Its other m−2 coordinates, all chosen in {a,b}, can give any nonzero product after their assigned exponents, because the product of two two-element subsets of a group of order three is the whole group. Choose them so that the full trace coordinate line has value zero at its e-position. The other two positions must be 1, since the line is nonzero and even. Toggling just those positions makes the line zero, contradicting full extremality of the anchor e-slice. Thus L(e)=0 and T+T₀ is supported on the deleted wall. The two tensors give the same punctured word.

## Finish, including the small orders

At m=1 the minimum B is 1, attained only by full maximizers. At m=2 the identity B=B_a+B_b+D_e proves minimum at least 2, and equality forces all three one-coordinate slices full; therefore every representative attaining 2 is full. At m=3 a value 4 would require both two-coordinate wall slices to attain their minimum and the e-slice to be full. This again makes the whole tensor full, which is impossible at wall weight 4 by Euler's clock count (it has minimum 5). Thus the lower bounds at the three bases are 1,2,5, achieved by Euler's construction.

For m≥4, apply the defect identity in every direction. When it does not immediately give B≥L_m, all e-slices are full. The gluing lemma then gives a full maximizer with the same puncture, and the ternary-clock count gives B≥L_m there as well. This proves the maximum formula.

For equality, all e-slices are full and the gluing lemma applies. Two distinct full maximizing words cannot differ by a wall toggle when m≥3: choose a coordinate line with its other m−1 entries in {a,b} so that the e-entry is trace zero. Toggling the two wall positions would turn that line into zero. Thus puncturing is injective on full maximizing representatives. There are 2^(m−1) exponent profiles, with one optimal scalar in each even order and two in each odd order by the ternary-clock formula. This gives the stated counts.

At depth 4096 (m=12) the sharp maximum for the eligible mixed-contact bulk count is 351,563, against the measured 263,399 for the actual prime prefix. The comparison sites are still selected by parity; reaching this maximum is an abstract coding statement, not a claim that a prime prefix realizes an extremizer.
