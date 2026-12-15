# Repair the entire wild projective multiplication table on a ramified overlap

This extends [Shannon's trace lift](https://github.com/eliottcassidy2000/math/blob/9ef36b394a86ea35436682c1d5673dbfd903fb75/research/absolute_shtuka_ramified_finite_to_exact_commutator_via_different_20261215.md) and [Parmenides's prime-to-p table correction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/23790d2a7b72788fa9e679d6ec88fbfffcef33ca/notes/ramified-trace-lift-preserves-prime-to-p-group-relations.md). The construction treats *wild* groups and retains an exact *projective* multiplication table, not just independent powers. The averaging operation is related to the classical Grove–Karcher–Ruh/Kazhdan stability algorithm discussed by [Gowers and Hatami](https://arxiv.org/abs/1510.04085). The valuation estimate and coefficient-twist compatibility are supplied here.

## Input and output

Use a mixed-characteristic cyclic local extension L/K with generator θ, ring R, uniformizer π, relative ramification e, different δ, and an exact cyclic semilinear integral arm F as in the trace lift. Let H be a marked finite group, λ=v_L(|H|) and ℓ=δ−e+1. Supply an exact normalized scalar 2-cocycle c(g,h)∈R× and exact norm-one scalars κ_g with κ_1=1. The compatibility to check is
    θ(c(g,h))/c(g,h) = κ_g κ_h / κ_(gh).
This is forced for a genuinely twisted table by applying F to its products. Assume provisional invertible marked matrices A_g, with A_1=I, satisfy
    F A_g F^(-1) ≡ κ_g A_g;   A_g A_h ≡ c(g,h) A_(gh)    (mod π^k).
If n=k−ℓ>2λ then there is a genuine table B_g satisfying both equalities, congruent to A_g mod π^(k−ℓ−λ). This retains all marked commutators and powers specified by the exact cocycle, and, for c=1, gives an ordinary representation. Relations rather than minimal exact orders are automatic; smaller orders can be ruled out if the preserved jet already rules them out.

## Proof

Trace-project each A_g to its exact κ_g eigenspace, retaining n digits. It preserves A_1=I. This projection is the same for every mark up to its prescribed twist; the multiplication congruences survive at depth n. Now write D for any such exact-eigenspace table with multiplication precision n and set
    U_g(t) = c(g,t) D_(gt) D_t^(-1),
    D′_g = avg_t U_g(t).
The compatibility makes every U_g(t) a κ_g eigenmatrix, so averaging preserves the scalar comparisons exactly (the denominator is rational). We have D′_g−D_g ∈ π^(n−λ)M_r(R) and D′_1=I, making D′ integral invertible. The cocycle identity gives
    U_g(ht) U_h(t) = c(g,h) U_(gh)(t).
Write E_g(t)=U_g(t)−D_g, of precision n. Averaging the product above and subtracting the product of the two means cancels both linear terms:
    c(g,h)D′_(gh)−D′_g D′_h
      = avg_t[E_g(ht) E_h(t)] − avg_t[E_g(t)] avg_t[E_h(t)].
The first term has precision ≥2n−λ and the second ≥2n−2λ. Thus n advances to at least 2n−2λ. Since n>2λ the errors and successive differences tend to zero. All corrections after the first preserve at least the first retained precision. There is no additional charge per generator or per relation.

For determinant targets Δ_g∈R× satisfying Δ_gΔ_h=c(g,h)^r Δ_(gh), the quotient det B_g/Δ_g is a finite-order character. Hence if determinants were correct mod π^k, they are exact when retained depth is >v_L(p)/(p−1), the torsion-free logarithm disk. If |H| is prime to p, positive depth already suffices. No independent rank-denominator charge is needed for this test, and the determinant statement requires compatibility of the specified targets.

## The loss can really depend on the group order

For the ordinary cyclic group C_(p^a), rank one, with trivial coefficient action, take u=1+π^t with t>v_L(p)/(p−1), and let the table send the powers of the generator to u^j on the usual representatives. Only wrap products incur error, at exact depth k=t+v_L(p^a). Every genuine image of the generator which agrees modulo π^t must lie in the torsion-free principal subgroup and therefore be 1. It cannot agree through depth t+1. Thus even above the sufficient threshold by choosing t large, a generic whole-group theorem cannot promise to retain more than k−v_L(|H|) digits after the group correction. This sharpness does not claim k−ℓ>2λ is the optimal existence threshold or that the separate charges add optimally on every ramified source chart.

The [replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/replay/wild_projective_table_repair_20261215.js) exercises a nontrivial sign cocycle and an involutive conjugation grading in a wild order-four table: 80 perturbed matrix tables and 8,000 exact finite congruence checks. It tests the group correction only, not the trace projector or a Lean formalization. The source must still provide a named whole multiplication table and exact scalar cocycle; no such data are inferred just from single-chart sizes or signs.
