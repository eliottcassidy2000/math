# The first logarithmic critical bank has an exact leading constant

The [fractional-cover law](https://github.com/eliottcassidy2000/math/blob/0962b71d9a96a0a25b21846698310be758969d57/research/erdos935-critical-near-optimal-fractional-cover-law.md) predicts a single logarithm when the fully spaced bank has two interior cuts, i.e. k=2r+1. At the threshold s=1−1/r and with a fixed surplus horizon Z>0, the unnormalized Lebesgue volume is exactly asymptotic to

    ε^(2r−1) log(1/ε) / [(2r−1)! B^(2r−1) ((r−1)!)²],
    B=s^(r−1)(1−s).

The leading constant is independent of Z (uniform probability on the simplex still divides by its volume). The logarithmic coefficient comes from the intersection of the two maximizing axes, not from their portions away from each other.

## Product-scale local model

Let p=2r−2, let x,y denote the two interior surpluses, and write z_i for the p boundary surpluses. The loss D=U*−U has the exact form

    D = B(1−exp(−x))(1−exp(−y)) + Σ_i z_i b_i(z,x,y),

where the b_i are continuous near the origin and b_i(0,0,0)=B min(i,k−i), with i indexed in the original gap list. Indeed on the boundary-zero slice the score is multi-affine in exp(−x),exp(−y); the two linear gains at the grid vanish, and their adjacent mixed derivative is −B by the [window derivative formula](https://github.com/eliottcassidy2000/math/blob/fa988ce87c1b999c0ad6cae697cd336c03c0a531/research/erdos935-fully-spaced-sharp-near-optimal-volume.md). The boundary contribution follows by integrating its derivatives from zero. Consequently, on a sufficiently small fixed cube the defect is uniformly within a factor 1±η of Bxy+Σ_i a_i z_i, with a_i=B min(i,k−i). Pick the cube small enough that it lies in the surplus simplex.

The global pair-occupancy bound from the fractional-cover theorem gives D≳xy+Σ z_i. Outside the small cube and at small ε, some interior coordinate must exceed the fixed cube radius (all boundary coordinates are O(ε)). Then the other interior coordinate is O(ε), with constant depending on the radius, so the excluded volume is O(ε^(p+1)) and cannot contribute to the logarithmic leading term.

## Integrate the logarithmic strip

For x,y in [0,d], the area with Bxy≤v for 0<v<Bd² is exactly

    (v/B)[1+log(Bd²/v)].

Integrate over nonnegative z with T=Σ a_i z_i≤ε, taking v=ε−T. The coefficient of ε^(p+1) log(1/ε) is

    1/[B (p+1)! ∏ a_i],

because the integral of ε−T over the scaled boundary simplex is ε^(p+1)/[(p+1)!∏a_i]. The term involving log(1/(1−T/ε)) contributes only O(ε^(p+1)). The two lists of boundary distances are both 1,…,r−1, giving the displayed formula. Comparing radius ε/(1±η) in the local model and letting η tend to zero removes the local approximation.

For r=2,k=5, B=1/4 and the constant is 32/3, so the volume is asymptotic to (32/3) ε³ log(1/ε). This is a finite-dimensional pulse-model calculation, not an all-starts result for Erdős #935.
