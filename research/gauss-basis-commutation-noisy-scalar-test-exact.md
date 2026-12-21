# Exact noisy two-basis test for the scalar receipt

Following [the noiseless two-basis test](https://github.com/eliottcassidy2000/math/blob/92161a7da187f1ff0e42bb45a0840f98e3c8379f/research/lagrange-binary-wreath-two-basis-tests-central-receipts.md), the unknown is X∈End(F₂^n), and each physical query chooses a basis-change matrix g and receives one bit: whether X commutes with g. The target is scalar versus nonscalar, not full recovery. Up to t reports may be flipped and up to s erased at announced positions. For n≥3 and 2t+s+2≤2^(n−1), the exact worst-case budget is **2t+s+2**, for both fixed and fully adaptive tests, with no test reread. For odd n≥5 the same conclusion holds up to 2t+s+2≤1+(2^n−1)(2^(n−1)−1).

## Pairwise-disjoint commuting fields

Identify F₂^n with the field F_(2^n) and write F for its field of multiplication operators. Fix an element α generating that field over F₂. Its multiplication operator has centralizer F: a commuting linear operator is F-linear on a one-dimensional F-space. For a fixed nonzero functional φ, define T_u=1+uφ for u∈kerφ, including u=0. These invertible maps satisfy T_u⁻¹T_v=1+(u+v)φ. Query the conjugate by each T_u of multiplication by α. I claim the centralizers T_u F T_u⁻¹ intersect pairwise in exactly the scalars.

Conjugating by T_u reduces to F and TFT⁻¹, with T−1 nonzero rank one. If A∈F and B=T⁻¹AT∈F, then rank(A−B)≤2 by subtracting the identity from T. But every nonzero map in F has full rank n≥3, so A=B. If A commutes with T, its rank-one image is invariant under A. A nonscalar field element would generate an extension of degree at least two, and every invariant subspace would have dimension divisible by that degree. Thus A is scalar. This produces 2^(n−1) pairwise incompatible tests for a nonscalar X, which can pass at most one of them.

For odd n≥5 use every transvection, together with the identity, as conjugating maps. The relative map now differs from 1 by rank at most two. Rank(A−B)≤4<n still forces equality. Every nonscalar multiplication operator has degree dividing odd n and hence at least three, so it cannot preserve the nonzero rank-one or rank-two image. Thus all these field centralizers remain pairwise disjoint outside the scalars. There are (2^n−1)(2^(n−1)−1) transvections, each uniquely specified by its nonzero image vector and a nonzero functional killing that vector.

## Sharp budget even with feedback

For the upper bound, use the indicated number of distinct tests from the bank. Without faults a scalar passes all, while a nonscalar fails all but at most one. After s erased positions at least 2t+2 remain, so a scalar has at most t reported failures and a nonscalar has at least t+1.

For the adaptive lower bound, erase the first s queries and answer pass to the first remaining one. Some nonscalar commutes with that basis change: if the change is nonscalar use it itself, and if scalar use any nonscalar. Fix that nonscalar X as the rival. For the next 2t queries report its true failures until t failures have been reported, then report only passes. The scalar requires at most t lies. The nonscalar also requires at most t lies, since at most 2t true failures can occur over those queries and the first retained query was a true pass. So any adaptive strategy using s+1+2t queries has one transcript consistent with the two different targets.

For n=4 this gives, for instance, four reads for one lie, six for two lies, and eight for three lies. This prices a finite one-bit comparison over matrix changes of basis; it does not convert an arithmetic obstruction or verify the proposed Tate proof.
