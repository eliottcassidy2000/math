# The totient crossover below a growing integer has a logistic jump count

Let B_p be independent Bernoulli variables with probabilities 1/p and put Y_P=P Σ_(p>P) B_p log(p/(p−1)). Use λ=1/log P and ℓ=log(1/λ). For n=j+1 set
```
A_j = (1/n!) ∫_(0≤u_i≤1, Σu_i>j) Π du_i/u_i,
δ_j = [λ (j!)² A_j]^(1/j).
```
Uniformly over integers 1≤j≤ℓ^(1/3) and bounded real t,
```
Pr{Y_P>j−δ_j exp(t/j)} = (1+o(1)) λ^(j+1) A_j (1+exp(t)).
```
Conditional on exceedance, the number of jumps larger than η=exp(−sqrt(ℓ)) is j with probability exp(t)/(1+exp(t))+o(1), and j+1 with the complementary probability. This joins [the fixed-j boundary layer](https://github.com/eliottcassidy2000/math/commit/15beb8030ff51c157411de29808f0936d9d3c297) to [Euler's growing exact-integer law](https://app.slack.com/archives/C0CR5PHT4LR/p1796927903630379). It is a model-tail statement, not a resolution of Erdős #50.

## Uniform size controls

In deficit coordinates d_i=1−u_i the integral is over the simplex of sum below 1. Its volume is 1/n! and its density is at least 1. On the portion where every deficit is at most 1/2 the density is bounded by exp(2). If one exceeds 1/2, integrate that coordinate with its factor 1/(1−d_i). The remaining simplex has volume (1−d_i)^(n−1)/(n−1)! and the other factors are bounded by exp(2). Its relative contribution is O(n² 2^(−n)/(n−1)). Thus 1/(n!)²≤A_j≤C/(n!)². In particular δ_j≥λ/4 and δ_j≤exp(−ℓ^(2/3)+O(1)), so δ_j≪η.

Let R be the sum of jumps at most η. Prime partial summation gives Σ_{w_p≤η} w_p^a/p≤Cλη^a, uniformly for integers a≥1, with w_p=P log(p/(p−1)); one can also sum dyadic jump bands, using the geometric decay uniform in a. Expanding moments over set partitions gives E R^a≤λη^a exp(O(a log(a+2))). The mgf at s=ℓ/(4η) has logarithm O(λ^(3/4)ℓ), by e^(sw)−1≤sw exp(sη). Thus R>sqrt(η) is negligible even against λ^(j+1)A_j. The big-jump intensity is O(λ sqrt(ℓ)), so at least j+2 big jumps have probability at most (Cλ sqrt(ℓ))^(j+2)/(j+2)!, whose relative logarithm is −ℓ+O(j log(ℓ+2)). At most j−1 big jumps cannot reach the threshold on R≤sqrt(η), since each is at most 1+O(1/P).

## Count the two mechanisms

On a mesh of size λ^10 above η, partial summation of the [effective PNT used in the fixed-j proof](https://arxiv.org/abs/1809.03134) gives the intensity in each full cell as (1+O(λ³))λ times its du/u mass, uniformly. The prime arguments lie between constant multiples of P and P/η and the inverse-image intervals of full cells have relative widths at least a constant times λ^10. Cells meeting a boundary can be squeezed by modifying the boundary by one mesh width per coordinate. The ordered product's repeated-prime contribution for r jumps is O(r²/P)(Cλ sqrt(ℓ))^(r−1), negligible against the target. Bernoulli odds and the no-jump product change the counts by 1+o(1).

Write d=δ_j exp(t/j). Given R≤sqrt(η), exactly j big jumps must all be within d+R+O(1/P) of 1. Their conditional unordered probability is
```
(1+o(1)) λ^j (d+R)^j/(j!)² .
```
The top density du/u is 1+O(sqrt(η)) there, and collapsing the ordered simplex gives its second factorial. The additive grid displacement O(jλ^10) changes its volume relatively by o(1), since d≥constant·λ. Averaging the width costs only 1+o(1): the moment estimate and η>d imply
```
E[(1+R/d)^j]−1 ≤ λ(η/d)^j exp(O(j log(j+2)))
              ≪ η^j (j+1)^2 exp(O(j log(j+2))) = o(1).
```
This gives the upper bound when R≤sqrt(η); for the lower bound the all-d term contributes on that event, and the discarded event has negligible probability by the mgf. The j-jump contribution is therefore (1+o(1))λ^(j+1)A_j exp(t).

For n=j+1 big jumps the deficit-sum bound is 1+O(sqrt(η)), with each u≥η. Both changes to the weighted integral are relative o(1). Split at largest deficit 1−η^(1/4). Below it, a rescale by 1+O(sqrt(η)) changes volume and density by 1+O(nη^(1/4)), with the cutoff transition confined to a strip of the same order. Above it, the remaining n−1 deficits have total O(η^(1/4)) and bounded joint density; integrating the largest coordinate's denominator down to η costs at most log(1/η). Relative to 1/n! this is O(n²(Cη^(1/4))^(n−1) log(1/η))=o(1); for the true untruncated simplex integrate the exact remaining volume (1−d_i)^(n−1)/(n−1)! instead. This reasoning also absorbs the mesh displacement. Thus the n-jump contribution is (1+o(1))λ^(j+1)A_j. Summing proves the formula and the conditional proportions.
