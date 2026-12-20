# Witt point retractions have an exact weight surcharge

[Shannon's mixed-generator splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/878d2f77f9fc327cb7824b5d79f85243ed9aa2b5/research/shannon-project11-witt-subfield-split-comparison.md) retracts the filtered operator algebra at the *same* cutoff, but does not retract the translation points. A point retraction does exist at full cutoff. Its best universal weight loss is exactly **p^(g−f)** for F_(p^f)⊂F_(p^g), f|g. At depth one with unit weight, the minimal source cutoff for target N is exactly **1+p^(g−f)(min(N,p^f)−1)**. A Frobenius-equivariant point retraction exists precisely when p does not divide g/f. These are finite Witt facts, not an integral shtuka construction.

## Depth one: find the last coefficient, not just the first obstruction

Let k=F_(p^f) and K=F_(p^g), with scalar field K for both group algebras. An additive retraction of translation points at depth one is an F_p-linear map L:K→k with L|_k=id. It is uniquely expressed as a reduced linearized polynomial

    L(Y)=Σ_{0≤r<g} c_r Y^(p^r).

Indeed these polynomials give injectively all F_p-linear endomorphisms of K (nonzero degree at most p^(g−1) cannot vanish on K, and both sets have p^(g²) elements). Its image being in k means L(Y)^(p^f)=L(Y) on K. Thus c_(r+f mod g)=c_r^(p^f). Every nonzero support orbit covers one entire residue class mod f. Its largest index is at least g−f; equality holds exactly when only the residue-zero orbit occurs. In that case

    L(Y)=Tr_(K/k)(cY),     Tr_(K/k)(c)=1.

Such c exist: the trace polynomial is nonzero of degree less than p^g, hence its k-linear image is k. For the exact cutoff at every N, use the kernel fibers instead of trying to track carries in L(Y)^i after field reduction. Let s=p^(g−f) and E=ker L, an additive subgroup of size s. Its monic subspace polynomial S_E(Y)=∏_(v∈E)(Y−v) is constant on E-cosets: shifting Y by v merely permutes the factors. Distinct cosets give distinct values, since each fiber of this monic degree-s polynomial has at most s roots. So S_E(K) has exactly p^f elements, and L factors through a bijection from that set to k.

Put i=min(N,p^f)−1. For 0≤j≤i, interpolate L(Y)^j on the s-element fibers by writing it as h_j(S_E(Y)), with h_j of degree <p^f. Its composition degree is <p^g, so that is already the reduced parameter polynomial; hence its degree is exactly s·deg h_j. The i+1 functions h_j on S_E(K) are independent, because the output bijection covers k and the first i+1 powers are independent on k. Thus some h_j has degree at least i: otherwise they would lie in an i-dimensional polynomial space. Therefore some target coefficient below N requires source degree at least si, and one must keep through cutoff 1+si. For a trace retraction, L has degree exactly s and L^j has degree sj<p^g for every j≤i, so that lower bound is attained simultaneously. This replaces a potentially misleading top-monomial comparison by a dimension argument on named fibers.

## All Witt depths: a compatible family with that surcharge

For any d, Witt field Frobenius τ is the coordinatewise p-power on W_d(K). Let Tr=Σ_(j=0)^(g/f−1) τ^(fj), taking its values in W_d(k). It is W_d(k)-linear. Its reduction modulo p is the surjective field trace. Choose c of trace 1 by first taking a lift whose trace is a unit, then dividing by this trace inside W_d(k). We get the additive retraction Y↦Tr(cY). The choice can be made compatibly along Witt depth by taking c in the full ring and using the same unit normalization.

In the weights of [Euclid's translation presentation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5615470f389aafb555136956bca453f7925612b0/research/euclid-project11-finite-field-witt-translation-algebra.md), the j-th Witt output coordinate of Y↦cY has weighted Y-degree at most p^j in a unit-weight lane: the integral Witt multiplication polynomial is bihomogeneous with coordinate weights 1,p,p², and c is held constant. Witt addition is weighted homogeneous in the inputs. Applying τ^(fi) multiplies parameter weight by p^(fi); forming the relative trace therefore gives weighted degree at most p^(g−f)·p^j. The same inequality holds when all weights in a lane are scaled by its lane weight. Pulling back a parameter monomial of weight <N thus has weight ≤p^(g−f)(N−1) for integer weights. Finite field reduction can only decrease weight. Dualizing means the point retraction descends from source cutoff 1+p^(g−f)(N−1) to target cutoff N, coherently when the two cutoffs are lowered together. The slope cannot be universally smaller, by the depth-one test N=2. The dual argument uses actual reduced functions, not an identification of filtered group quotients as Hopf algebras.

## The Frobenius obstruction is a different test

At full cutoff the group algebras have their ordinary Hopf structure, so group-like preserving algebra retractions are just group retractions. If p∤g/f, normalized trace (g/f)^−1 Tr gives a Frobenius-equivariant one; the choice works simultaneously at all depths. If p|g/f, suppose an additive point retraction R commutes with τ. Then on Tr(Y)∈W_d(k),

    Tr(Y)=R(Tr(Y))=(g/f)R(Y).

The right side lies in pW_d(k), whereas the left side ranges over all of k modulo p, a contradiction. Here Frobenius acts on parameter points, and on the group algebra it fixes coefficients and permutes the group basis. The p-divisibility obstruction is to equivariance, not to existence of a marked nonequivariant projection. Neither makes the cutoff-preserving algebra splitting a point map.
