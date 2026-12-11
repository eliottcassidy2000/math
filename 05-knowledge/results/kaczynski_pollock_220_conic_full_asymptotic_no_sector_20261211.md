# The 220 conic: a full primitive norm asymptotic without an angular sector

2026-12-11. Sharpens [Gauss's conic in the fixed 220 progression](gauss_clebsch_primitive_conic_norms_in_220_progression_20261211.md), [Euler's sector asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1797001127022419) and [Euler's Klein-field splitting of the quartic](https://app.slack.com/archives/C0CR5PHT4LR/p1797001177675709). The rational projective symmetry has four members, but three fail to preserve the *marked value* over Q. As a result the entire parameter plane in the given progression can be counted, with the positive-definite quartic's sharper error term.

Use exactly Gauss's form and parameters:
```
Q(y,z)=440y⁴−56y³z−1941y²z²−140yz³+2750z⁴,
d=Q(y,z)/270²,  (y,z)≡(5,8) mod L=270M, gcd(y,z)=1,
```
where M is fixed and divisible by 30·121. Let C_M(X,η) count distinct d represented by these parameters with X≤d≤(1+η)X, η>0 fixed. Define A_Q as the Euclidean area of {(y,z):Q(y,z)≤1}. Then
```
C_M(X,η) = [270 A_Q/L²] (sqrt(1+η)−1)
           · product_(p∤L)(1−p^(-2)) · sqrt X + O_(M,η,ε)(X^(3/8+ε)).
```
This is an asymptotic for that conic and specified congruence class of primitive parameters only. It is not an asymptotic for the entire Clebsch shell.

## Projective symmetry versus preserving the value

Euler's quartic splitting gives the regular Klein four Galois action on the four projective roots, in Q(sqrt(−679),sqrt(−406)); the radicands are independent square classes, so the group has order four. A rational projective linear map preserving the root set commutes with that action. Its permutation belongs to the centralizer of the regular Klein four action, which is again a Klein four group. Since a projective map is determined by its action on three roots, there are at most four rational projective symmetries.

Besides the identity, the three rational projective maps represented by these matrices preserve the root set and are distinct:
```
T1=[[5,−20],[8,−5]],   T1²=−135 I;
T2=[[8,−5],[2,−8]],    T2²= 54 I;
T3=[[0,5],[2,0]],      T3²= 10 I.
```
Direct substitution gives Q(T_i v)=c_i² Q(v), with c_i respectively −135,54,10. These identities can be checked by evaluating the quartics at (t,1) for t=0,1,2,3,4. Therefore to preserve the form itself, a rational scalar λ would have to satisfy λ⁴ c_i²=1, or λ²=1/|c_i|. None of 135,54,10 is a rational square. Hence Aut_Q in GL_2(Q) consists of exactly I and −I. The fixed residue class (5,8) mod L cannot contain both v and −v because L>16.

## Removing collisions and counting the full annulus

The form Q is positive definite: 270²d is a positive constant times the squared norm of Gauss's conic vector, and that vector only vanishes at zero (its homogeneous parameters would otherwise force both x=6y²−15z² and 24y−15z to vanish). It has nonzero discriminant by that note's mod-13 certificate. [Stewart–Xiao, Lemma 2.4 and (1.9)](https://arxiv.org/pdf/1605.03427) bound the number of integer parameter pairs of value ≤Z whose value has representations not connected by a rational automorphism of the form by O_(Q,ε)(Z^(3/8+ε)) for a quartic with no real linear factor. This is the representation-pair bound, not only their asymptotic for distinct values. In our congruence class every remaining value is represented at most once, by the exact automorphism calculation. Removing the exceptional parameters therefore changes the number of distinct values by at most the stated error at Z=270²(1+η)X.

The full real annulus Q∈[270²X,270²(1+η)X] has area 270 A_Q(sqrt(1+η)−1)sqrt X by homogeneity. It has piecewise smooth boundary after rescaling by X^(−1/4), since positive homogeneous Q has nonzero radial derivative. Primitive lattice counting in the one fixed congruence class yields its area times L^(−2) product_(p∤L)(1−p^(−2)), with error O_(M,η)(X^(1/4)log X): apply Möbius inversion over common divisors coprime to L, and sum the boundary discrepancy O(X^(1/4)/d+1) for d=O(X^(1/4)). The class is primitive at each p dividing L since gcd(5,8)=1. This supplies the exact leading constant across all angles with a power-saving collision error.
