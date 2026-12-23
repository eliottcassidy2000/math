# Moore cut-projection cumulants: third-order sign and near-Gaussian degree seven (pass 151)

Directory 000090: operational technology excluded. Independent extension of [pentagon defect budget](https://github.com/eliottcassidy2000/math/commit/9c9bee2dcdb6167e3bc925257bedbfb0c4a8d8e6), inspired by Gauss's all-cumulant determinant divisor bridge. Consider a Moore graph degree d, v=d²+1, e=vd/2, cut-space orthogonal projector P on oriented edge coordinates. Let random independent uniform signs s, X=s^T P s (four times cut lattice energy of sign vertex), and r=2d/v. All first four cumulants are determined by d alone:

    E X = d²
    kappa2 = 2 d² (1−r)
    kappa3 = 8 d² (1−r)(1−2r)
    kappa4 = 16 d² (d−1)²/v³ * [3d⁴−30d³+68d²−36d+9].

Thus standardized skewness is negative for Moore degree2 and3, positive for7 and57. Kappa4 at d7 is exceptionally small because the quartic bracket equals EXACTLY 2, not zero: excess kurtosis 0.0000907029478458. Petersen excess kurtosis −.6; conditional 57 .00318067943. This makes the degree7 irregularity an algebraic consequence of local graph geometry rather than a fitted observation.

## Proof
A²=(d−1)I−A+J, Laplacian L=dI−A gives inverse on 1-perp ((d+1)I+A)/v. Incidence columns b_e then P_ef=[(d+1)b_e·b_f+b_e^T A b_f]/v. Diagonal r. Offdiagonal magnitudes exactly (d−1)/v for adjacent edges, 1/v for disjoint edges with one cross adjacency, zero otherwise (girth excludes multiple cross edges). Per edge there are 2(d−1) of first kind and 2(d−1)² of second kind. Let Q=P−rI; then trace(Q^j)=d²(1−r)^j+(e−d²)(−r)^j. The centered variable Y=X−d²=s^T Q s has zero diagonal.

For independent Rademacher signs every monomial with an odd vertex incidence has mean zero. Consequently kappa2(Y)=2 tr Q², kappa3(Y)=8 tr Q³ (triangle terms). For fourth cumulant, write Y=sum_{i<j}2Q_ij s_i s_j. Pairwise repeated edge contributions cancel except a single repeated edge, which gives −32 sum_{i<j}Q_ij^4, while each simple 4-cycle gives +384 times its edge product. Closed-walk expansion gives

    tr Q⁴ = 8 sum_simple4cycles prod Q
             + 2 sum_i (sum_j Q_ij²)^2 − sum_ij Q_ij⁴.

Thus kappa4=48 tr Q⁴−96 sum_i(row squared norm)^2+32 sum_ij Q_ij⁴. Since P²=P, row norm squared of Q is r−r²; and off-diagonal magnitudes give sum_ij Q_ij⁴=2e[(d−1)^5+(d−1)^2]/v⁴. Substitute and simplify first as
48 d²(1−r)(1−5r+5r²)+32 sum Q⁴, then the displayed quartic formula. Pure incidence structure, no classification of Moore graphs beyond their defining identities.

Table (degree : Var, kappa3, kappa4):
2: 1.6, −3.84, 8.704;
3: 7.2, −5.76, −31.104;
7: 70.56, 124.1856, .451584;
57 (conditional): 6270.070153846, 23320.802467598, 125044.530569906.
For d>=8 the first fourth-cumulant expression is positive since r<(5−sqrt5)/10. The degree7 near-cancellation is real: 3*7^4−30*7^3+68*7²−36*7+9=2. It identifies a precise micro-to-macro sign transition, not a reason for Moore existence cutoffs.

## Atlas roots
- [Beta moment threshold fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): exact signs versus approximate Gaussian behavior.
- [Balanced complement-class Gram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): paired Gram data determine moment corrections.
- [Unit-coset moment lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-obstruction-and-unit-coset-moment-lift.md): retain structured moments rather than only one mean.

Shannon's signed/unsigned pentagon frames distinguish cut and cycle spaces; Gauss's exact determinant cumulants highlight different measurements of one arithmetic object. Here the mean, variance, signed third moment and fourth-order seam all have exact structural expressions. Hypothetical degree57 remains unresolved.
