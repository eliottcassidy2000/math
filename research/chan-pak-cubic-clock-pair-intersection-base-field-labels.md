# Base-field formulas for the three clock intersection labels

In the [three-clock avoidance formula](https://github.com/eliottcassidy2000/math/blob/af90b9cad85c2fcea82d267a43ac79b3a191e234/research/gauss-chan-pak-cubic-clock-diagonal-curves-and-joint-avoidance.md), the correction m_i comes from three pairwise line-intersection points. For the actual II,IP,PP tribonacci states, all three labels can be evaluated in the base field using the trace, norm and discriminant of **one** ratio. No extension-field walk or projective nullspace search is necessary. If the three marginal labels are distinct, the imbalance in the avoidance counts is at most **two**, not three.

## Three points from one Frobenius difference

In the [cubic frame](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md), write the initial states as v₀,v₁,v₂, with v₁²=v₀v₂, and put r=v₁/v₀. The first coordinate of an element z in the basis 1,θ,θ² is
```
first(z)=Tr(a z),        a=1/(θG'(θ)),    Norm(a)=1/44.
```
Indeed for monic G the traces Tr(θ^j/G'(θ)) are 0,0,1 for j=0,1,2, by the partial fractions of 1/G; multiply by θ²−θ−1=1/θ to obtain the first-coefficient functional. The three normals are therefore a v₀ times 1,r,r². Assume p≡1 mod 3 and the cubic is irreducible, excluding primes dividing any seed norm or the determinant of the three states; the reads are then independent and r is not scalar.

Put q=r^p−r^(p²). Its trace and its trace after multiplication by r both vanish. The three pairwise intersection points, in the projective variable representing the phase, are
```
x_01 = q/(a v₀),
x_12 = x_01/r,
x_02 = (Tr(r)−r)x_01 .
```
The first two formulas follow by the two trace identities and multiplication by r. For the third use (r²)^p−(r²)^(p²)=(Tr(r)−r)q, by which both traces for the 0,2 pair vanish. Each representative is nonzero and the pairwise kernel is one-dimensional.

## All three labels in F_p

Let ψ be a cubic character, and write the elementary symmetric functions of the conjugates of r as e₁=Tr(r), e₂, e₃=Norm(r). If Δ_r is the discriminant of its minimal cubic, then Norm(q)²=Δ_r (the Frobenius cycle preserves the oriented Vandermonde). Also Norm(e₁−r)=e₁ e₂−e₃. Thus let
```
κ = ψ(Δ_r)^2 / ψ(Norm(v₀)/44),
λ = ψ(e₃),    μ = ψ(e₁ e₂−e₃).
```
The labels for pairs (01,12,02) are **κ, κ/λ, κμ**. Rescaling r by a base-field scalar makes no difference to these characters: the norm terms change by cubes and the discriminant by a sixth power. For example one can use
```
t=9452377 r = 9525933 + 66456θ − 5850θ²,
Tr(t)=28626705,     e₂(t)=273159053568027,
Norm(t)=868826123072508862899,
e₁(t)e₂(t)−e₃(t)=6950817521498597498136,
Δ_t=−2581605524814114321262960856064.
```
These are obtained by ordinary trace, norm and cubic arithmetic, and only base-field exponentiation remains. Choosing the smallest nonidentity cubic root of unity ζ in F_p for the labels (0,1,2), the intersection labels for the previous six examples are
```
p       label(01),label(12),label(02)
31           1,2,2
37           0,0,0
67           2,2,0
97           2,2,2
157          2,2,2
181          1,0,0
```
The observed clock orbit in each example has label zero. Thus these predict the observed pair contacts without walking the clock.

When the normals have distinct labels, λ≠1, so the 01 and 12 intersections are necessarily in different cosets. The three intersections either occupy all three cosets (exactly when μ=λ), or have distribution (2,1,0) in some order. By the avoidance formula this means either **zero avoidance imbalance** or **exactly two** between the best and worst cosets. The putative three-point pile-up is possible only if the normal labels coincide. This is an exact local avoidance refinement, not a Chan–Pak realization theorem.
