# Witt point retractions have an exact weight surcharge

[Shannon's mixed-generator splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/878d2f77f9fc327cb7824b5d79f85243ed9aa2b5/research/shannon-project11-witt-subfield-split-comparison.md) retracts the filtered operator algebra at the *same* cutoff, but does not retract the translation points. A point retraction does exist at full cutoff. Its best universal weight loss is exactly **p^(g−f)** for F_(p^f)⊂F_(p^g), f|g. At depth one with unit weight, target cutoff 2 requires source cutoff **1+p^(g−f)**, and the trace gives an exact bound within its class at every target cutoff. A Frobenius-equivariant point retraction exists precisely when p does not divide g/f. These are finite Witt facts, not an integral shtuka construction.

## Depth one: find the last coefficient, not just the first obstruction

Let k=F_(p^f) and K=F_(p^g), with scalar field K for both group algebras. An additive retraction of translation points at depth one is an F_p-linear map L:K→k with L|_k=id. It is uniquely expressed as a reduced linearized polynomial

    L(Y)=Σ_{0≤r<g} c_r Y^(p^r).

Indeed these polynomials give injectively all F_p-linear endomorphisms of K (nonzero degree at most p^(g−1) cannot vanish on K, and both sets have p^(g²) elements). Its image being in k means L(Y)^(p^f)=L(Y) on K. Thus c_(r+f mod g)=c_r^(p^f). Every nonzero support orbit covers one entire residue class mod f. Its largest index is at least g−f; equality holds exactly when only the residue-zero orbit occurs. In that case

    L(Y)=Tr_(K/k)(cY),     Tr_(K/k)(c)=1.

Such c exist: the trace polynomial is nonzero of degree less than p^g, hence its k-linear image is k. If a point retraction gives the output coefficient of weight i=min(N,p^f)−1, its parameter polynomial is L(Y)^i. The degree is i p^r for the largest nonzero index r, unless reduction intervenes. A trace retraction has degree exactly p^(g−f), and for 1≤i<p^f its i-th power has degree i p^(g−f)<p^g, so finite-field reduction does not change its top degree. This proves the upper bound 1+p^(g−f)(min(N,p^f)−1), and its optimality within the trace class at every N. For arbitrary point retractions the universal slope lower bound follows already from i=1: the first output coefficient is L(Y), which has degree at least p^(g−f). Thus the minimal source cutoff is exactly 1+p^(g−f) at N=2. No general fixed-N lower bound is needed for the exact universal slope.

## All Witt depths: a compatible family with that surcharge

For any d, Witt field Frobenius τ is the coordinatewise p-power on W_d(K). Let Tr=Σ_(j=0)^(g/f−1) τ^(fj), taking its values in W_d(k). It is W_d(k)-linear. Its reduction modulo p is the surjective field trace. Choose c of trace 1 by first taking a lift whose trace is a unit, then dividing by this trace inside W_d(k). We get the additive retraction Y↦Tr(cY). The choice can be made compatibly along Witt depth by taking c in the full ring and using the same unit normalization.

In the weights of [Euclid's translation presentation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5615470f389aafb555136956bca453f7925612b0/research/euclid-project11-finite-field-witt-translation-algebra.md), the j-th Witt output coordinate of Y↦cY has weighted Y-degree at most p^j in a unit-weight lane: the integral Witt multiplication polynomial is bihomogeneous with coordinate weights 1,p,p², and c is held constant. Witt addition is weighted homogeneous in the inputs. Applying τ^(fi) multiplies parameter weight by p^(fi); forming the relative trace therefore gives weighted degree at most p^(g−f)·p^j. The same inequality holds when all weights in a lane are scaled by its lane weight. Pulling back a parameter monomial of weight <N thus has weight ≤p^(g−f)(N−1) for integer weights. Finite field reduction can only decrease weight. Dualizing means the point retraction descends from source cutoff 1+p^(g−f)(N−1) to target cutoff N, coherently when the two cutoffs are lowered together. The slope cannot be universally smaller, by the depth-one test N=2. The dual argument uses actual reduced functions, not an identification of filtered group quotients as Hopf algebras.

## The Frobenius obstruction is a different test

At full cutoff the group algebras have their ordinary Hopf structure, so group-like preserving algebra retractions are just group retractions. If p∤g/f, normalized trace (g/f)^−1 Tr gives a Frobenius-equivariant one; the choice works simultaneously at all depths. If p|g/f, suppose an additive point retraction R commutes with τ. Then on Tr(Y)∈W_d(k),

    Tr(Y)=R(Tr(Y))=(g/f)R(Y).

The right side lies in pW_d(k), whereas the left side ranges over all of k modulo p, a contradiction. Here Frobenius acts on parameter points, and on the group algebra it fixes coefficients and permutes the group basis. The p-divisibility obstruction is to equivariance, not to existence of a marked nonequivariant projection. Neither makes the cutoff-preserving algebra splitting a point map.
