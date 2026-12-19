# Uniform-block lift completions: an exact higher-rank nesting penalty

**PROVED over a DVR.** Generalize the [rank-two lock example](https://github.com/eliottcassidy2000/math/blob/d1b9e6ce8833c90c12a0d2311456418bb957f793/research/cauchy-absolute-shtuka-partial-lift-nested-completion-penalty.md). Let G=U⊕W, with U≅R^r, W≅R^s. Write D=π^a U for the fully requested deep lattice, a>0. The weak eligible set is D plus the graph of a map C on B=π^b W, b≥0; in the fixed bases write its columns as (C e_j,π^b e_j), so C denotes a matrix W→U. The first stage requests a full basis of the deep slot and leaves weak columns unconstrained. The second requests full bases in both slots. All indices below are valuations, and late lattices must lie inside first-stage lattices.

Ignoring nesting, the two optimal lengths are ar and ar+bs. Put t=min(a,b) and compute the nonzero Smith pivots π^(d_i), 0≤d_i<t, of C modulo π^t. Then the **least nested final length** is
```
ar + bs + sum_(d_i<t) (a−d_i).
```
If b≥a, *every* first-stage optimum gives this same extra length. If b<a, the free part of the first completion can optimize the residual, but the exact additional bill is still the one in the formula. In particular the independent optimum can nest iff C≡0 mod π^min(a,b). No Frobenius condition is included.

## Derivation

A first-stage optimum projects onto all W and intersects U in D, so it is precisely
```
L_T = { (x,w) : x mod D = T(w) },     T: W→Q=U/D.
```
The usable weak coordinates of a nested second-stage lattice are exactly π^b times ker(C̄−π^b T), where C̄ is reduced in Q. Keep D, take all these usable weak coordinates, and lift them through the original graph. This attains the minimum for this fixed T: every nested eligible basis has its weak projections there, and its deep projections lie in D. The extra cost is length im(C̄−π^b T).

As T varies the residual matrices are precisely all matrices over R/π^a whose reduction modulo π^t is fixed. Put that reduction in Smith form; the two changes of bases lift to invertible changes over R/π^a. A diagonal lift with entries π^(d_i) and all other entries zero attains sum(a−d_i). For the lower bound in any lift, the first k nonzero pivot columns can be divided by their π^(d_i) and the resulting residue columns are distinct coordinate columns modulo π. Their lifts therefore extend to an ambient basis over R, and the subgroup they generate before division has length exactly sum(a−d_i) in (R/π^a)^r. Additional columns cannot reduce it. For b≥a, T has no effect at all.

The construction is an actual priority-quotient model, not an arbitrary non-realizable packet: append auxiliary coordinates f_1,…,f_(r+s), take quotient by their rational span, and in the marked deeper flag use lifted vectors π^a e_i+f_i and C e_j+π^b e_j+f_(r+j). Intersecting with the ambient lattice forces their coefficients to be integral. The two induced actual lattices are exactly the ones above. This is the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction at a nesting seam: two sets of own-slot Smith factors see ar and bs but do not see the truncated transverse matrix. For example with r=s=2, a=5, b=2 and C=diag(1,π), the standalone final length is 14 and the exact nested length is 23; C=0 keeps the same standalone price while the penalty disappears.
