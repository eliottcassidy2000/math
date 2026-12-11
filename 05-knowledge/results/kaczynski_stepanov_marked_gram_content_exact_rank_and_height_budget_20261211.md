# Marked Gram comparators: exact local gains, with the archimedean bill

**Proved.** This extends the [rank-two commutator test](stepanov_rank_two_commutator_exact_discriminant_budget_20261210.md) from the three-dimensional trace form to arbitrary rank, and then fixes one actual primitive integral mark. The mark can give a genuine rank-two finite gain of M² at index M, beyond the unmarked balanced-lattice exponent. In the isotropic model that apparent gain is paid exactly by the marked archimedean area. This is a comparison theorem and obstruction for Gram/minor constructions, not abc, not absolute shtuka descent, and not a claim about an unpublished proof.

## The full local content, including the dyadic exception

Let O=Z_p, L free of rank n, B a nondegenerate symmetric form, and λ_1≤⋯≤λ_n its integral Smith orders (shifting B by a scalar power of p permits fractional orders too). Let α_r be the minimum finite order of det(B(x_i,x_j)) over r vectors of L with nonzero minor. Set μ_r=Σ_(i≤r)λ_i. Then

    α_r=μ_r  at odd p;
    α_r=μ_r+ε_r  at p=2,   ε_r∈{0,1}.

Precisely, split B by integral congruence into p^j times unimodular blocks B_j. At the threshold s=λ_r, let m be the total rank below s and d=r−m. The extra digit ε_r is one iff d is odd and B_s modulo 2 is alternating (all its diagonals are zero). This is a block of a single valuation, not the full initial reduction. For an independent pair of r-tuples — the mixed matrix B(x_i,y_j) — the content is **always exactly μ_r**, including at 2. Thus the difference between repeated and independent frames is one explicit binary digit, even at arbitrarily deep scales.

Here is an elementary integral proof. At the least valuation, if a diagonal attains it then split a unimodular rank-one summand after scaling. Otherwise an off-diagonal attains it: at odd p replace its pair by their sum to obtain a unit diagonal; at 2 their even diagonals and odd cross term give a unimodular rank-two summand. Continue orthogonal elimination, making successive Jordan scales explicit. For any two input matrices X,Y, Cauchy–Binet expresses their determinant in terms of the r-minors of B, giving μ_r as a lower bound. Some standard row and column minors attain it when X,Y can be chosen separately.

For the same tuple, a leading r-minor of B in the Jordan coordinates must contain every coordinate below s and take the other d coordinates at s, on both rows and columns. If the projection of the tuple to the lower blocks has deficient rank modulo p, all these terms vanish. Otherwise change the tuple basis modulo p so that its last d columns vanish on the lower blocks. Each determinant of r selected rows then factors into the determinant of the lower columns and the determinant of the chosen threshold columns. After division by p^μ_r, the leading Gram determinant becomes a unit times the Gram determinant of the last d columns in B_s modulo p. At odd p a nonsingular symmetric form is diagonally split so each d is possible. At 2 an alternating form has exactly the even nondegenerate dimensions; a nonalternating nonsingular symmetric form is congruent to an identity matrix. For this last assertion split unit directions; if an alternating plane remains, one split unit plus that plane is congruent to three unit lines (in a unit-plus-hyperbolic basis e,f,g take e+f, e+g, e+f+g). Thus only the stated odd alternating case fails.

When it fails, take all lower basis vectors and (d−1)/2 even unimodular planes from B_s at order s, plus one vector from the next such plane with unscaled self-pairing 2 mod 4. In an even unimodular plane with diagonal 2a,2b and odd entry u, at least one of a,b,a+b+u is odd. This tuple attains μ_r+1. Every displayed valuation has a genuinely nonzero local determinant. CRT can realize any finite list of these valuation minima simultaneously on a single global tuple, since exact valuation is an open congruence condition; no archimedean bound is inferred from that lifting.

## Fix a primitive mark v, rather than optimizing it away

Let r≥2, and require the first column to be the same primitive v throughout. Let α_r(v) be the resulting content.

**Anisotropic mark.** Put a=B(v,v)≠0. The Schur complement

    B_v(x,y)=B(x,y)−B(v,x)B(v,y)/a

is a possibly fractional nondegenerate form on L/Ov. Exactly

    α_r(v)=v_p(a)+α_(r−1)(B_v).

Indeed the determinant is a times the Gram determinant of the remaining columns for B_v, and every quotient vector lifts. This includes the full dyadic exception above. Since the Jordan orders of B_v sum to v_p(det B)−v_p(a),

    α_r(v) ≤ [(r−1)/(n−1)] v_p(det B)
              + [(n−r)/(n−1)] v_p(a) + 1_(p=2).

**Isotropic mark.** Now B(v,v)=0; let p^s O=B(v,L), and set W=(v^⊥∩L)/Ov with its induced nondegenerate integral form. Exactly

    α_r(v)=2s+α_(r−2)(B|W),    α_0=0.

For any tuple, split off the first companion with minimal order of B(v,−) among that tuple by unimodular column operations. The other r−2 columns may then be taken in v^⊥. Expansion in the row and column of v gives minus the square of that pairing times their Gram determinant on W. Conversely use a primitive generator of the pairing ideal and a minimizing tuple on W. The all-zero pairing case yields zero and is irrelevant to the nonzero content. Since v is primitive, extend it to a basis of v^⊥, then append a generator for the pairing ideal; the same expansion in the full basis gives v_p(det B)=2s+v_p(det B|W). For n>2 this bounds α_r(v) by [(r−2)/(n−2)]v_p(det B)+[(n−r)/(n−2)]2s+1_(p=2).

## What the two costs really buy

Let B_0 be one fixed integral form on Z^n with its fixed real Euclidean norm, and L have index D. Unmarked same-frame determinants have common finite divisor at most 2(|det B_0|D²)^(r/n), by averaging the Smith orders. The real exterior bound has degree 2r, so at the natural isotropic coordinate scale D^(1/n) the best universal exponent is still 2r/n. Scalar lattices show sharpness at that exponent. The mixed comparison of separate lattices L_1,L_2 has the analogous bound (|det B_0|[Z^n:L_1][Z^n:L_2])^(r/n) without the dyadic factor. For a fixed anisotropic v over Q the additional term is charged to the actual integer B(v,v), bounded by ||B_0||||v||² in the same frame, not an independent reservoir.

A marked isotropic packet gives a sharper instructive **positive local construction**. Take an ambient integral hyperbolic pair v,u with B_0(v,v)=B_0(u,u)=0 and B_0(v,u)=1, keep v fixed, and put

    L_M={w:B_0(v,w)≡0 mod M}.

Its index is M for any composite M, and rank-two content with first vector v is exactly M², all primes and powers at once. The literal companion M u gives determinant −M². But every nonzero comparison forces |B_0(v,w)|≥M and hence ||v||||w||≥M/||B_0||. Even if a common real frame is rebalanced by a determinant-one diagonal on the hyperbolic plane, its area cost cannot fall below M. This is a marked finite gain beyond the unmarked exponent in rank n>2, and simultaneously an exact demonstration of where it is paid. It avoids spending degree or counting a vanished minor; it fails the strict **net** gain test.

A basic dyadic witness is diag(1)⊕2^s[[0,1],[1,0]] with r=2, s>0: one diagonal mark at lower depth leaves an odd chosen direction in an alternating threshold plane. Same-frame content is s+1; independent frames attain s. Thus no mixed comparison may silently retain a dyadic “bonus” from a repeated-frame argument.

## Handoff

Active concepts: primitive isotropic mark, quotient pairing, threshold parity, actual minor, and independent norm. The marked jet conductor in the [integral self-duality note](harmonic_hermite_jet_conductor_residue_self_duality_20261210.md) preserves the finite pairing but does not by itself supply a smaller norm; the [curved mixed-characteristic support](habiro_curved_support_mixed_characteristic_lift_20261210.md) supplies a genuinely different completion, not yet a comparison norm. The next positive test should transport one live marked minor through a comparison whose archimedean scale is not simply the spectral scale of this same global bilinear form. A candidate that merely glues more local Gram frames, raises the exterior rank, or invokes a new basis at every prime has precisely the content and the cost just calculated.
