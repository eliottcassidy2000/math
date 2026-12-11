# Exact joint gonality laws for a whole bank of subcritical budgets

The [connected determinant scaffold](https://app.slack.com/archives/C0CR5PHT4LR/p1796998561482999) reduces a bank to one common ray when it is connected. The [two-pencil formula](kaczynski_flat_gonality_shear_exact_joint_law_and_cubic_onset_20261211.md), [independently sharpened by Hadamard](https://github.com/eliottcassidy2000/math/blob/b6b867f5e652b7b0412da38967150432ac9f2dc4/05-knowledge/results/hadamard_shear_gonality_two_line_determinant_onsets_20261211.md), handles two rays. There is a finite exact extension to arbitrary fixed-width banks, with no pairwise cutoff. It works for any compact centrally symmetric tested regions K_i in R² satisfying max_{v,w∈K_i}|det(v,w)|<1 separately for each i. This includes all individual shear budgets t_i<1, even when joint regions allow independent rays.

For a set partition P of the read indices, define K_B=∩_(i∈B) K_i for its blocks B, and choose a deterministic ordering of those blocks. Sum the following contributions over all partitions:
* For the one-block partition, the contribution is area(K_B)/(2ζ(2)).
* For a partition of r≥2 blocks, write K_j for their intersections. Use the finite sum
```
  [2^(1−r)/ζ(2)] Σ_(d,a,z_3,...,z_r)
        ∫_(SL₂(R)) 1_K1(g e_1) 1_K2(g(a,d)) ∏_(j≥3) 1_Kj(g z_j) dg,
```
where dg is the same determinant-shell Haar measure as in the two-pencil formula. Here 1≤d≤max|det(K_1,K_2)|, 0≤a<d and gcd(a,d)=1. Each z_j is a primitive integer column on a ray different from all other marked columns. It only needs to satisfy
```
  |(z_j)_2| ≤ max|det(K_1,K_j)|,
  |a(z_j)_2−d(z_j)_1| ≤ max|det(K_2,K_j)|.
```
These bounds make the sum finite. Optional pairwise determinant bounds among later z_j's can further prune it. The total is exactly the Haar probability that all tests succeed. Consequently it is the joint limiting probability for any fixed bank of slope shifts covered by the existing Hecke or primitive-horocycle limit. As usual the limiting transfer requires null boundaries, which hold for the sheared diamonds.

## Proof: group by equal ray, then retain one common frame

Each K_i contains at most one primitive lattice ray, since a pair of independent lattice vectors there would have determinant a nonzero integer. A successful bank therefore has a unique partition of its read indices into equal-ray blocks. For the one-block case apply the primitive Siegel mean divided by two. For r≥2 choose signed vectors along all r rays, requiring positive orientation on the first two; there are exactly 2^(r−1) such choices. In Z², move the first primitive column to e_1 and use its integral stabilizer to put the top coordinate of the second column in [0,d). Its primitivity is precisely gcd(a,d)=1. The remaining columns have the stated determinant bounds in this same integral frame. Every orbit of such full lists has trivial stabilizer because the first two columns are independent. Haar unfolding over SL₂(Z), with covolume ζ(2), gives the displayed integral. Different partitions do not double count: their distinct-column requirement records exactly where the pencil changed. For r=2 this reproduces the φ(d)/d shell law. For any scaffold edge the two index tests must be in the same block, so entire connected scaffold components can be merged before enumeration. The finite frame is what remains when the scaffold is disconnected.
