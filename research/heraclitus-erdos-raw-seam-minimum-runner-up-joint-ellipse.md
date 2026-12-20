# Joint ellipse of the two smallest raw seam gaps

Combine the [exact runner-up recurrence](https://github.com/eliottcassidy2000/math/blob/1eb4912c3572c9ab59129eaca59a8f3d02322666/research/erdos-omission-raw-gap-exact-runner-up.md) with [Euler's minimum correction](https://github.com/eliottcassidy2000/math/blob/ef8078d1c875827d8c76053ad294ab6de096dd54/research/euler-omission-raw-gap-perron-arcsine-law.md). In the reference #600/#1033 seam, let n=L−2. For n≥15 the smallest and second distinct positive magnitudes a_n,b_n are two sequences for the same cubic P(z)=z³−4z−16. Let λ be the real root, α the root in the upper half-plane, and ρ=|α|.

The normalized secondary corrections are **not independent and not scalar multiples**. Divide the two centered errors by their separate amplitudes at ρ^n, calling the results X_n,Y_n. Their joint distribution is uniform phase on the ellipse
```
X² + Y² − 2XY cos θ = sin² θ,
θ = |arg((20−5α+36/α)/16)| ≈ 0.86873858.
```
The two leading estimates err in the same direction with limiting frequency 1−θ/π ≈ 72.3472%. Moreover the runner-up/minimum ratio has its own nondegenerate arcsine correction: if R(z)=(20−5z+36/z)/16 and C(z)=64z/P′(z), then
```
(λ/ρ)^n (b_n/a_n − R(λ))
  = 2 Re(C(α)(R(α)−R(λ))(α/ρ)^n)/C(λ) + o(1).
```
So the quotient has infinitely many overshoots and undershoots even though its leading limit is 1.038598….

**Calculation.** Use A(u,v,z)=(4u,6v,4u+v), B(u,v,z)=(v,4z,4u+v). The runner-up is 16 times the first coordinate after BBA then B^(n−3) from (0,4,0). The row after BBA is (0,96,16); subsequent first coordinates are 96,64,384. Extending backwards by the recurrence gives b₀,b₁,b₂=−20,80,64. The negative initial number is just a recurrence seed, not a magnitude at that depth. The numerators of the two generating functions over 1−4t²−16t³ are 64t and −20+80t+144t². Evaluating their quotient at t=1/z gives R(z), so the full runner-up decomposition is b_n=C(λ)R(λ)λ^n+2 Re(C(α)R(α)α^n). Its phase differs from that of the minimum because Im R(α)=−(5+36/ρ²) Im(α)/16≠0.

Both centered sequences sample the same irrational rotation: as in Euler's proof, the irreducible cubic has splitting group S₃; a conjugate of α/ᾱ has modulus λ/ρ>1, so it is not a root of unity. Hence the normalized pair samples (cos t,cos(t+arg R(α))) with uniform t. The equal-sign arc has length 2π−2θ. Subtract R(λ) a_n from b_n and divide by a_n ~ C(λ)λ^n to get the ratio law. The explicit roots and values were evaluated independently from the recurrence; the ellipse and sign frequency are exact consequences, not numerical fits.

This is a description of the ranked corrections in the reference omission host, not a solution to either unrestricted Erdős problem.
