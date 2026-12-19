# Exact one-site channel erasure in the comparison triangle

In the [coupled remainder triangle](https://github.com/eliottcassidy2000/math/blob/8308f7c8823eae765266734b5d0c438c7856283e/research/erdos-higher-full-coupled-remainder-covering-triangle.md), pair constraints force identical optimal local loads at every site, not merely after symmetrization. An exact erasure experiment distinguishes a local repair from a distributed one.

Let each of k≥3 sites have three channels, each serving two of three obligations. Write h=(h₁,h₂,h₃) for half the pair demands, M=J−I for the coverage matrix, and z*=M⁻¹h for the vector of unperturbed per-site channel masses. Assume z*>0 and the channel costs are Mᵀη for positive dual prices η. Erase the **smallest-mass** channel s at exactly one named site. The exact increase in optimal total cost is

```
2 z*_s min(η_s, (k−2) min_{j≠s} η_j).
```

This holds for real positive demands, not only arithmetic ones. For the #935 example r=385, the site masses in residue order (5,7,11) are (1,11,19)/240 and dual prices are (199,197,193). Erasing remainder 5 at one site costs 193/120 when k=3, and 199/120 for every k≥4. On three sites the cheaper repair changes the loads at *all* sites. On four or more, the cheaper repair changes only the damaged site. The resulting exponent is 6113k/120 plus this surcharge, within the marked comparison model.

## Proof

For a site write its load deviation e=Mz−h. Each pair of sites satisfies e_i+e_j≥0 in each coordinate. Summing the pairs proves the baseline k η·h. Equality forces each pair deviation to vanish by positivity of η, so with k≥3 every site has e=0; invertibility of M makes the optimizer unique.

In the erasure experiment average only the undamaged sites, so they share a deviation f. Two undamaged sites imply f≥0, and pairing one with the damaged site requires f≥−e. The increase in cost is therefore at least

```
Σ_j η_j [ (e_j)_+ + (k−2)(−e_j)_+ ] .
```

Since M⁻¹=J/2−I, erasure at s gives e_s−Σ_{j≠s}e_j=2z*_s. The contributions that can pay this equation are positive e_s and negative e_j for j≠s. All opposite signs only increase their required sum, so the cheapest coefficient in the formula gives a lower bound.

For equality there are two explicit repairs. In the first, set e_s=2z*_s and all other components zero, with f=0. This sets damaged channel s to zero and increases its other channels by z*_s. In the second, choose j≠s, put e_j=−2z*_s and f_j=+2z*_s with all other entries zero. In the damaged site this increases channel j by z*_s and decreases the other two, including s, by z*_s. At each other site it decreases channel j by z*_s and increases the other two. All masses stay nonnegative because s was smallest. Choose the cheaper repair.

This is the three-obligation analogue of the [projective-plane channel erasure](https://github.com/eliottcassidy2000/math/blob/af4c85a663e498f4c0f30e2d09f546c29d7bf719/research/littlewood-erdos935-projective-plane-channel-erasure.md), but only one site loses the channel; the pair system lets other sites absorb the load. The comparison LP does not prove that the marked arithmetic stratum is populated, or solve Erdős #935.
