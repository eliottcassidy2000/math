# The square-shell pin collisions disappear in the full scalar curve

The [two-pin Gauss fingerprint](https://github.com/eliottcassidy2000/math/blob/6aa18aadc152f3b53caa5c69a0cbff4c3ec2f8ef/research/tournament-clock-two-pin-gauss-fingerprint-and-square-collisions.md) has explicit non-reflection collisions on square path sizes under uniform costs. These pairs **never** collide in the full scalar inverse budget, regardless of the two positive pin speeds. The separator works even if a rank-one source hides one pole. More generally it holds whenever the two marked Green blocks have the same trace and off-diagonal entry but different determinants.

## Two visible poles

Work on the unbiased N-site path with c_j=1, and write one pin Green block as
```
 G_P = [[a,b],[b,d]],    Δ=ad−b².
```
The source at the pins is u=(L a−b,L d−b), with L=N/2−1: the full row sum of G at a pinned site is N/2 times its diagonal, then the two pin columns are subtracted. The [baseline expansion](https://github.com/eliottcassidy2000/math/blob/97537bd96e27c6d68e6def9e9ef19aa081018e40/research/tournament-clock-two-pin-baseline-and-cost-coded-identification.md) has constant intercept U=s+t, two-pole matrix K=diag(s^(-1/2),t^(-1/2)) G_P diag(s^(-1/2),t^(-1/2)), and first numerator moment M=u_1²/s+u_2²/t.

Suppose two scalar curves agree and both poles are visible. Divide all speeds in both candidates by their **common** U to assume s+t=1; this preserves equality, just by a common time and budget dilation. Put x=s, so the common measured trace T and determinant D of K force
```
 H := T/D = [a(1−x)+d x]/Δ.
```
Likewise the measured ratio M/D is
```
 [ (L a−b)²(1−x) + (L d−b)² x ]/Δ
  = L² (a+d) H − L² − 2Lb H + b²(1−L²)/Δ.
```
To get the second expression, use a²(1−x)+d²x=(a+d)[a(1−x)+dx]−ad and ad=Δ+b². For equal trace a+d and common off-diagonal b, the only remaining dependence is on Δ. It is nonzero for N≥5 because L²≠1 and b>0. Thus two different determinants cannot agree on all scalar data; this proof also covers equality of both pole positions achieved by suitably retuning speeds.

## One visible pole is not an escape

If both curves have only one visible positive pole ρ, the positive source is the Perron eigenvector of K. This implies M/ρ=uᵀG_P^(-1)u. Write u=L G_P 1−(L+1)b 1. Then
```
 M/ρ = L²(a+d+2b) − 4L(L+1)b
       + (L+1)² b² (a+d−2b)/Δ.
```
Again at fixed trace and b it strictly distinguishes different Δ. Finally two visible poles plainly cannot imitate a single visible pole in an exact positive rational expansion.

## Apply to every square family

For N=m², put c=1 for odd m and c=2 for even m. The centered pins have outer lengths (N−c²)/4 on both sides and inner separation (N+c²)/2. The displaced pins have outer lengths (m+c)²/4 and (m−c)²/4 and inner separation (N−c²)/2. In both cases the product of the two outer lengths is the same, so the Green off-diagonal b is the same. Their outer-length sums differ by c², and the sums of their squares differ by N c²; hence the two Green traces are equal. But the Green determinant is (left outer length)(right outer length)(inner separation)/N, so the determinants differ. The criterion applies to all the previously constructed square-shell collisions, including {2,7} versus {4,8} at N=9.

This distinguishes a shell count from a full marked spectrum: the zero-frequency quadratic marker loses the labels, yet the curvature data repair this particular loss without changing the costs. It is not a proof that all uniform-cost two-pin scalar collisions are impossible.
