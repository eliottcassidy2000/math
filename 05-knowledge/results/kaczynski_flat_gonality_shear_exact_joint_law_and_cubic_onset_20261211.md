# The two-shear gonality law after the common-ray regime

[Shannon's shear transport](https://github.com/eliottcassidy2000/math/commit/e074b6f2f38486b9e40ae6c9c8377c0accd037e0) identifies the joint Haar sample for slopes separated by D. For fixed integer D≥2 and 0<t<1, the limiting probability that both normalized gonalities are at most t is exactly
```
    2t²/((D+2)ζ(2)) + 1/(2ζ(2)) · Σ_(k≥1) [φ(k)/k] J_k(D,t),
    J_k(D,t) = ∫_(B_0(t)×B_D(t)) δ(det(v,w)−k) dv dw.
```
Here B_r(t)={ (x,y): |x|+|y−r x|≤t }. Only k≤Dt² contribute. The first term is the old shared-pencil mass. The positive terms are new independent rays, now distinguished by the integer index k of the parallelogram they span. This gives a finite integral description for the entire marginal-one-ray regime, not just where the shears force one common direction.

As ε=Dt²−1 tends to zero from above, the new mass first opens cubically:
```
   P(both short) − P(shared short ray)
         ~ 2 D² ε³ / [3 ζ(2) (D²−1)²].
```
This is a statement about the limiting lattice law; interchanging that limit with a shrinking finite-p threshold needs an effective equidistribution estimate.

## Unfold the index-k pairs

Each diamond individually admits at most one primitive unoriented ray for t<1 (its determinant bound is t²). Thus the joint indicator is exactly the number of common rays plus the number of ordered pairs of distinct rays in their corresponding diamonds. Unfold the former by the primitive Siegel mean; the intersection area is 4t²/(D+2). For the latter, count positive-orientation ordered vector pairs and divide by two (there are two sign choices with positive determinant for each pair of unoriented rays). Orbits of integer primitive column pairs of determinant k under SL₂(Z) have representatives with columns (1,0),(a,k), where a runs over the φ(k) units modulo k. This follows by reducing the first primitive column and applying its integer stabilizer in the second coordinate. Each ordered pair has trivial stabilizer. Haar unfolding on the space of lattices gives an integral over SL₂(R) for each orbit, normalized by ζ(2) as in [the one-diamond calculation](kaczynski_flat_hodge_eigen_gonality_explicit_lattice_distribution_20261211.md). The map g→g[[1,a],[0,k]] transports that Haar measure to k^(-1)δ(det−k)dM: factor the matrix into its determinant-one part and the scalar sqrt(k). Combined with the factor two this proves the formula. Hecke transfer is the same as in the one-diamond calculation, or use Shannon's primitive horocycle transfer when applicable.

For an explicit ordinary integral, set w=(u,z+Du). For fixed x,u in [−t,t], the ranges for xz and −uy are [−A,A] and [−B,B], with A=|x|(t−|u|), B=|u|(t−|x|). Their convolution density at h=k−Dxu is
```
    [(A+B−|h|)_+ − (|A−B|−|h|)_+] / |xu|.
```
Integrate over x,u (axes have measure zero). The possible determinant values are bounded by the largest determinant between a vertex of one diamond and a vertex of the other, Dt².

## Open the first overlap

Scale to t=1 and set δ=D−1/t². The maximal positive determinant D occurs only at the two signed copies of (v,w)=((1,0),(1,D)). Near one, use v=(1−a,y), w=(1−b,z+D(1−b)), with a,b≥0, |y|≤a, |z|≤b. The determinant deficit is
```
          Da+Db+y−z+O((a+b)²).
```
Since D≥2, the linear term is at least (D−1)(a+b), so the shell at deficit δ lies in a+b=O(δ). On scaling by δ the linear shell therefore gives the leading volume, with a smooth perturbation (one can integrate in the positive coordinate a+y). In the four nonnegative coordinates a±y,b±z, the Jacobian is 1/4 and the positive linear coefficients are (D+1)/2,(D−1)/2,(D−1)/2,(D+1)/2. Integrating on a simplex shell gives per signed copy
```
                 2 δ³/[3 (D²−1)²] .
```
Double for both signed copies and multiply by t² for the original determinant-shell scale. Since δ~Dε and t²→1/D, J_1 has leading term 4D²ε³/[3(D²−1)²]. Only k=1 has opened, so divide by 2ζ(2) to obtain the cubic onset.
