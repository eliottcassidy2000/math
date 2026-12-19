# Integral lift thickness beyond finite-field total-star equivalence

This extends the triangular-to-diagonal comparison in Abdón, Oliveira, Capaverde, Pérez and Privitelli, [arXiv:2612.27711v1, §5](https://arxiv.org/html/2612.27711v1#S5). Their total-star equivalence retains the exponent kernel modulo q−1 on every truncated torus and transfers finite-field point counts on the matched tori (or using the triangular equation's weighted prefix strata). It does not identify the two ordinary affine counts. The question here is what has to be retained if the **same marked comparison** must also work over finite integral lifts.

## The two required exponent reads

Work over the unramified p-adic integers with residue field F_q, p odd. On its unit tori modulo p^k the Teichmüller factor is cyclic of order q−1, and the principal-unit factor is (Z/p^(k−1))^f after p-adic logarithm, where q=p^f. For an exponent matrix E with one column per monomial (including a labeled coefficient slot for each), the unit parameter map evaluates all monomials simultaneously. Two matrices of the same shape push uniform unit tuples onto exactly the same *marked monomial-value distribution* iff their kernels agree modulo q−1 and modulo p^(k−1). Indeed each image is a finite subgroup with uniform pushforward. Dualizing, its annihilator is the kernel of E acting on one character per monomial. Decompose that character group into the cyclic tame factor and f copies of the indicated principal-unit cyclic group. For the augmented matrices in the paper a shared constant monomial allows its character coordinate to absorb the row of ones, recovering the unaugmented kernel condition. The principal-unit condition is vacuous at k=1.

Consequently these two kernel reads transfer all common-coefficient zero counts on unit tuples at level k, and may be imposed on each truncated unit stratum. The stronger termwise transfer of Theorem 5.1 has an explicit integral form: use the paper's upper triangular chart on the Teichmüller factor; on principal-unit logarithms use a p-adically invertible upper triangular chart satisfying the *same named column equations* modulo p^(k−1). Its transpose on log coordinates matches each monomial. A single p-adic chart with exact column equations gives compatible bijections at every level. For the diagonal comparison with exponents e_j the natural chart is U_p=(d_ij/e_j). It is in GL_n(Z_p) iff v_p(d_ij)≥v_p(e_j) for i≤j and diagonal valuations agree column by column, v_p(d_jj)=v_p(e_j). If the mixed monomial is present one must also satisfy U_p w=1 for its fixed marked exponent vector w, or the corresponding finite-level congruence. This is not a claim about tuples with positive valuations outside the unit strata.

## Exact arbitrarily thick residue fibers

Over Z_3 take m≥1, E=3^m and a≡1 mod 3, and compare
```
F_m = x^E + x^(2E)y^E + x^(2E)y^(2E)z^E + a,
G   = x + y + z + a.
```
The two reductions are totally star-equivalent over F_3 by the paper's triangular criterion: all diagonal exponents are odd, and all strict upper entries are even. In particular they have the same residue-field counts on each matched prefix torus, including the full unit torus. Over units at every depth, use the actual unimodular triangular substitution (X,Y,Z)=(x,x²y,x²y²z) to turn F_m into X^E+Y^E+Z^E+a. Its tame signs are ±1. Three sign triples survive, each with exactly one plus. Over any one such residue root, the sum of powers is congruent to −1 modulo 3^(m+1), and it is uniform on the additive residue coset −1+3^(m+1)Z_3 at all finer resolutions. Each signed principal unit has E-th power uniform on its sign times 1+3^(m+1)Z_3, by logarithm; fixing either two variables already leaves the third uniform on the desired additive coset. Thus, writing N^×_k for unit zeros modulo 3^k,
```
N^×_k(F_m) =
  0                                             if v_3(a−1) < min(k,m+1),
  3 · 3^(3(k−1) − max(0,k−m−1))                 otherwise.
N^×_k(G) = 3 · 3^(2(k−1)).
```
This counts the same three named residue fibers, not an average over changing charts. For a=1 the ratio of the counts is exactly 3^min(k−1,m), and eventually equals 3^m. For a=1+3^L with 1≤L≤m, every lift of all three roots works through level L, and every one dies at level L+1. The diagonal roots lift forever. There is no upper bound on this delay under finite-field total-star equivalence alone. An exact enumeration at m=1 on unit triples gives F and G counts (3,3), (81,27), (729,243) for a=1 at levels 1,2,3; for a=4 they become (3,3), (0,27), (0,243).

## Transfers

The [marked Smith lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguishes an integral exponent filtration from a full-rank rational picture. The [Cayley wild filtration](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md) predicts the split between unchanged tame counts and a principal-unit defect. The [marked pencil comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) suggests retaining the actual labeled local map rather than just a determinant; here the same column relation is checked on both unit factors. The new example proves an exact local thickness and delay. It does not resolve a global height inequality or construct an absolute shtuka.
