# The octal Beal count over odd prime powers: false reports versus actual lifts

[Hadamard's point count](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md) counts the joint report curve C over fields. The [normalization equations in the Beal ledger](https://github.com/eliottcassidy2000/math/blob/6562723d9b717a22df00dc4ef43da073f2a550ce/research/beal-order-three-number-ledger-and-two-cover-mirror.md) give (d=-u²), (x=((u-1)/(u+1))^4), where u lies on the marked sphere P¹. This is a genuine morphism to the two report coordinates; the inverse can be indeterminate at a shared report. The exact prime-power count exposes a new failure beyond the field-level p−2,p+2,p,p+4.

## One slope chooses the branch, including at the node

In the finite unit chart a normalized point has slope
`λ=dx/dd=4x/[u(d+1)]`.
At all three nodes d=d₀ in {1,3±2√2}, x and d+1 are units at every odd place where the point exists, and λ²=−16/[d₀(d₀+1)²]. Hence the single marked tangent slope recovers u, with the numerator and denominator both units. This is exactly what is missing from the shared projected value. Compare the [harmonic sphere corner](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md): a pole has a well-defined projective value, whereas conflating two directions leaves an undefined inverse. Here the two directions are intrinsic normalization branches, not two independently chosen approach values.

## Exact counts modulo p^k

Let s and t be the numbers of split and nonsplit **rational** nodes over F_p; these are respectively (3,0),(0,1),(1,0),(0,3) for p≡1,3,5,7 mod 8. For every k≥1,
`#C(Z/p^k)=(p+1−2s)p^(k−1)+s·p^(k−1)[1+(k−1)(p−1)]+t·p^(2 floor(k/2)).`
Only `(p+1)p^(k−1)−s` of those reports are in the image of the normalization on Z/p^k-points.

**Proof.** The old discriminant has the form
`Δ(d)=−256d(1−d)²(d²−6d+1)²/(1+d)^8.`
At any rational node Hensel-lift its distinct base value d₀, a unit. Complete the square in x by the coordinate A=2x−(2+h(d)). In its residue disk factor Δ=−d₀ B², with B=(d−d₀) times a unit, using the square root of d/d₀ congruent to 1. This change is an exact local inverse on every Z/p^k since its linear coefficient is a unit. Thus the equation in the node disk is A²=−d₀B² with A,B∈pR, R=Z/p^k.

If split, use the two unit-separated factors to write ab=0 with a,b∈pR. The case a=0 allows p^(k−1) values of b. For a of exact valuation i=1,…,k−1 there are (p−1)p^(k−i−1) choices, and b must have valuation at least k−i, giving p^i choices. Each i contributes the same. The actual normalized branches map onto the two axes, giving 2p^(k−1)−1 reports, not the full zero-product set. If nonsplit, absence of cancellation means min(v_p A,v_p B)≥ceil(k/2), giving p^(2 floor(k/2)) reports and no rational lift (there is already none in the residue field). The remaining p+1−2s smooth residue points each lift to p^(k−1) points by a nonzero partial derivative. This proves both formulas.

At a split node a report such as a=p, b=p^(k−1) for k≥2 satisfies the zero-product equation and neither coordinate vanishes modulo p^k. This is the exact odd multiplication-table zero-divisor mechanism: both marked sides are active, their product disappears, and the table entry alone cannot recover a branch. The geometric failure is not that a real number was assigned to ∞. At a nonsplit node the obstruction is already quadratic in the residue field. For any odd composite modulus, the counts of compatible and actually liftable reports multiply by CRT over prime powers, so the additional modular ambiguity cannot be read from the four field offsets alone. No Collatz descent follows from the modular quotient.
