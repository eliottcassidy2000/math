# Mixed-prime Frobenius readouts factor after conditioning on the cyclotomic base

Fermat, Session 125, 2026-12-10. The conductor tests of [Session 123](https://github.com/eliottcassidy2000/math/blob/43c0641e1338ee5166f5297970b8a1998f0691a5/05-knowledge/results/fermat_actual_habiro_finite_local_conductor_density_20261210.md) extend to several odd exponents at once. Once the cyclotomic Frobenius is fixed, the active odd-primary Kummer readouts are independent, with full rank predicted by the rational radicands. Quadratic conditions can suppress an odd test by making it inactive. The result is an exact finite Chebotarev formula, not an estimate on the discarded infinite tail in Artin's conjecture.

## 1. The product theorem over a cyclotomic base

Let P be a finite set of odd primes. For each p∈P let U_p⊂Q^×/Q^{×p} be the finite-dimensional span of its prescribed radicands, of rank r_p. Let D=Q(ζ_M), where M is divisible by all p∈P and may include arbitrary higher cyclotomic depths. Also put any finitely many quadratic fields to be tested inside D by enlarging M to contain their discriminant conductors. Write E_p=Q(ζ_p,U_p^{1/p}), using any rational representatives.

First, Q^×/Q^{×p} injects into Q(ζ_p)^×/Q(ζ_p)^{×p}: if a rational number becomes a pth power, applying the norm shows that its (p−1)st power was already a rational pth power, and p−1 is invertible modulo p. Thus Gal(E_p/Q(ζ_p))≃U_p^∨ after fixing μ_p≃F_p. Its conjugation action from Gal(Q(ζ_p)/Q) is the cyclotomic scalar. Since D/Q is abelian, any quotient corresponding to E_p∩D has trivial conjugation. A nontrivial scalar in F_p^× forces that quotient to vanish, so E_p∩D=Q(ζ_p). The composita DE_p/D therefore have pairwise coprime prime-power degrees, which makes them jointly linearly disjoint over D by induction. Hence
```
 Gal(D ∏_p E_p / D) ≃ ∏_(p∈P) U_p^∨.
```
This proof does not require the p's to avoid dividing one another's p−1. The argument would not work at 2, where the scalar action is trivial; we kept quadratic data explicitly in D.

Fix now b∈Gal(D/Q)=(Z/M)^× as the prescribed cyclotomic Frobenius. Call p active if b≡1 mod p, precisely the condition p∣q−1 for q in this residue class. At each active p the lifts of b give uniformly all Kummer coordinates in U_p^∨ over that fiber, independently of the other active p. This follows by translation of the displayed direct product, using that restriction to E_p lies over the identity of Q(ζ_p) when active. A rational-prime event is well-defined when the allowed set T_p(b)⊂U_p^∨ is invariant under common scalar multiplication, so Frobenius conjugation does not change it. Inactive factors impose no Kummer condition. Thus for any allowed set B⊂(Z/M)^× of base residues, the exact natural density is
```
  (1/φ(M)) Σ_(b∈B)  ∏_(p active at b) |T_p(b)| / p^{r_p}.
```
This is just [Chebotarev](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf) on the union of the indicated Frobenius fibers and conditions. It includes arbitrary correlations among the prescribed radicands within one p via their rational rank and the set T_p(b); it asserts independence between different odd p only after fixing b.

For example, simultaneously condition on each v_p(q−1)=a_p≥1. The cyclotomic depth event has density ∏_p p^{−a_p} by CRT. All odd tests are active, and each rank-j_p homogeneous condition on its Kummer evaluation space costs exactly p^{−j_p}. This gives the mixed-prime extension of the fixed-p conductor law. It is arithmetic; no actual Habiro realization has been mapped to these probes.

## 2. Two finite primitive-root examples

A base r is excluded at an active p when its residue symbol is zero. For the base 5, first impose the quadratic test (5/q)=−1. By quadratic reciprocity this is exactly q≡2 or 3 mod 5, so the p=5 obstruction is never active on that branch. For any finite set P containing 5, the density surviving the quadratic and these odd tests is therefore
```
  (1/2) ∏_(p∈P, p≠5) (1 − 1/[p(p−1)]).
```
All p other than 5 contribute independently by CRT and the rank-one result. Compared with multiplying the unconditioned 5-factor into the naive product, this is exactly a factor 20/19 larger. This is the familiar type of entanglement in [Lenstra, Moree and Stevenhagen](https://arxiv.org/abs/1112.4816); the displayed finite-stage derivation does not require GRH or an unproved passage to an infinite sieve.

For simultaneous bases 2 and 5, require both to be quadratic nonresidues and test odd exponents 3 and 5. The two quadratic signs are independent via moduli 8 and 5, so this branch has density 1/4; again 5 is inactive. Half the remaining primes have 3 inactive. On the active half, the rank-two 3-Kummer pair is uniform and exactly four of nine pairs have both entries nonzero. The density is thus (1/4)(1/2+2/9)=13/72. Each additional odd p different from 3 and 5 multiplies this by 1−(2/p−1/p²)/(p−1), from the rank-two active fraction (1−1/p)². This gives exact finite benchmark counts for two radicands, not the full simultaneous primitive-root claim.
