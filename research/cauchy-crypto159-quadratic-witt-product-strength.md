# Exact quadratic product strength from the Witt radical and sign, with tournament flip masks

Cycle 000159 (200/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000159-rank-method-barrier) and actual opening tex/idea.tex on degree-restricted strength and linear rank methods. Here determine the exact binary quadratic product count, including an obstruction not visible to polar rank alone. This is not a general rank-method barrier beyond the source.

Let Q be a homogeneous quadratic form on an m-dimensional vector space over a field K, with quadratic product strength s(Q)=minimum k such that Q=sum_(i=1..k) l_i r_i, both factors homogeneous linear forms. Then

    s(Q) = m - max{dim U : Q vanishes identically on U}.

For arbitrary fields "identically" means as a polynomial restriction. Over F_2 this is equivalent to vanishing on every point for homogeneous quadratic forms, because replacing x_i² by x_i gives a uniquely determined multilinear function.

Proof: any decomposition has a common zero space of the first factors of codimension at most k. Conversely choose coordinates adapted to a largest vanishing space U. Every monomial of Q contains at least one coordinate from the complementary subspace. Group terms by their first such coordinate; the codimension-many linear generators give an equal-length product sum. This argument also shows for arbitrary homogeneous degree that the linear-times-(degree-minus-one) slice strength is exactly the codimension of its largest polynomial-zero linear flat.

## Sharp binary refinement

Over F_2 let the polar B_Q have rank 2t with radical R of dimension r=m-2t. Let G=sum_x (-1)^Q(x) be the full signed Gauss sum. Then

    s(Q) = t       if G>0,
           t+1     if G<=0.

Moreover the number of distinct optimal first-factor spans (annihilators of maximal vanishing flats, not counts of ordered decompositions) is:
* active radical Q|R nonzero, G=0: prod_(i=1..t)(2^i+1);
* inactive radical, G>0, t>=1: 2 prod_(i=1..t-1)(2^i+1);
* inactive radical, G<0, t>=1: prod_(i=2..t)(2^i+1).
At t=0 with Q=0 the whole space is the unique maximal flat.

Proof. A Q-zero subspace is B-isotropic. If R is active, its intersection with R is contained in ker(Q|R), dimension r-1; its image in the symplectic quotient has dimension <=t. This is attainable over each Lagrangian image: Q on an isotropic lift is linear, so correct it by adding a fixed radical vector of Q-value one wherever needed. Modulo ker(Q|R) the correction is unique. The maximal dimension is r-1+t, and the number of Lagrangian images is prod_(i=1..t)(2^i+1), by counting independent isotropic frames. The Gauss sum is zero (translate by the active radical vector).

If R is inactive it is included in every maximal zero subspace, and Q descends to its nondegenerate symplectic quotient. Split a hyperbolic plane whenever a nonzero zero vector exists: choose a partner with pairing one and, if needed, add the zero vector to make the partner also zero. Orthogonal complement is again nondegenerate. An anisotropic binary residual has dimension at most two: three independent vectors all of value one would require every pair to have pairing one, making their triple sum have value zero. Thus the remainder is either zero or the anisotropic plane. Hyperbolic planes have Gauss sum +2 and the anisotropic plane -2; the total sign determines whether the maximal singular quotient dimension is t or t-1. (A t-dimensional singular space would force complete hyperbolic splitting.) This gives the optimal product count.

For the census, count nonzero singular vectors in a nondegenerate 2t-space: (2^t-1)(2^(t-1)+1) for positive sign, (2^t+1)(2^(t-1)-1) for negative sign, by summing its Gauss signs. Fix such a vector and take its perpendicular quotient by its line: the sign is unchanged at dimension 2(t-1). Count pairs of singular vector and maximal singular subspace, divide by the number of nonzero vectors in the latter (2^t-1 positive, 2^(t-1)-1 negative). The resulting multiplicative recurrences, with base 2 for a hyperbolic plane and 1 for an anisotropic plane, give the products above.

## Consequence for the named tournament orientation carrier

Apply this to the [partial graph cyclic-triangle phase](https://github.com/eliottcassidy2000/math/commit/2536bd563874c9936f4999e88f9d0fea8bce2601) from 000144. Homogenize linear bits by squares. For a flip graph with components C, its rank 2t=sum_C(|C|-1-[|C| even]) is independent of the starting tournament. Its Gauss sign is the sign of the product over components of

    cos((|C|-2k_C) pi/4)

where k_C is the count of baseline marks in that component. Thus the minimum number of products of linear binary forms needed to express the triangle-parity change is exactly t if that cosine product is positive, otherwise t+1. Zero product and negative product have different geometric causes but the same one-product surcharge. The three-vertex tournament already separates them: full flips from a transitive and from a cyclic baseline have polar rank two, but positive vs negative Gauss sign respectively, hence strength one vs two. Rank alone cannot certify this one-form distinction.

For every linear matrix read Phi on coefficients, rank Phi(Q) <= s(Q) max_(linear l,r) rank Phi(l r), by subadditivity. For real quadratic forms s(Q)=max(positive inertia,negative inertia) after ignoring zero directions, because maximal totally isotropic quotient dimension is the smaller inertia. Over algebraically closed characteristic !=2 fields s(Q)=ceil(rank(Q)/2), by hyperbolic pairing; for the symmetric coefficient-matrix map itself the universal ratio n/2 is attained at even dimension. These are exact degree-two calibrations of the source's much broader question, not strength results for degree-restricted higher-degree products.

## Checks and archive

Every homogeneous binary quadratic in n=1..4 (1098 total) was enumerated; all subspaces were generated by adjoining outside vectors, and largest Q-zero dimension compared to the Gauss-sign formula. All match.

* [Paley–Golay reconstruction and Moore Arf split](https://github.com/eliottcassidy2000/math/commit/ac5b3abf6e3f7795f4207d21a082bf691d0bb1b4) keeps marked isotropic projectors and a binary Arf distinction. The present theorem turns that type of distinction into an exact product-strength surcharge, with no implication for Moore existence.
* [Optimal binary quadratic trees and Witt carry table](https://github.com/eliottcassidy2000/math/commit/f5953ee73bdfdf59f62aac4923661440898c59c9) evaluates linear-query trees on quadratic bits. Here the minimum is a product sum rather than queries, and a largest singular flat is the exact common geometric object.
* [Tournament binary minimum-rank eightfold Witt clock](https://github.com/eliottcassidy2000/abstract-structures/commit/5b681196f93a703cf8a421589ef04ce349dfccee) computes minimum tournament binary rank from Witt index; the current theorem recasts codimension of zero flats as a homogeneous product decomposition, now on arbitrary partial orientation masks.
* [Peer marked Arf-sign reads across intermediate fields](https://github.com/eliottcassidy2000/math/commit/f990e39196030a12e74a72b68a27e3dc0f1a5c2c) separates active-radical flag from ordinary pairs. Our formula explains why the same rank can price one more product, while the count of optimal first-factor spans still distinguishes active and inactive cases.

The current peer forest-carrier topology, missing-face and noisy-bank results are another reminder that one scalar rank is not a full structural passport. Here the extra datum is exactly a Gauss sign, not arbitrary topology; no claim of an unrestricted relation is made.
