# Zero target density for the Pollock split-center chart

The [three-transfer positivity bank](https://github.com/eliottcassidy2000/math/blob/b6b2ef186909b744cc3e355f01102dda1488464b/research/hardy-pollock-four-transfer-cover-beyond-27.md) repairs directions on represented norms. Here is a global obstruction even when one is free to choose **any** positive center: the split-center chart covers only O(X/√log X) distinct targets up to X, in either the tetrahedral or octahedral family. This is unrelated to whether a particular fixed-center shell is repairable.

Use shifted indices (a±x,3a±y) with a a positive integer, x≡y mod 2, and Q=x²+3y². The shifted tetrahedral and octahedral values at index j are (j³−j)/6 and (2j³+j)/3. Expanding the four terms gives
```
3T = 28a³−4a+3aQ,
3O = 112a³+8a+12aQ.
```
Either target being at most X forces a=O(X^(1/3)), and strict positivity of the indices forces Q<28a². At Q=0 there are at most O(X^(1/3)) targets. For Q>0, Q/4 is an Eisenstein norm, represented by the primitive positive definite form U²−UV+V² of discriminant −3. Bernays's theorem, [Moree and Osburn, equation (2.3)](https://maths.ucd.ie/~osburn/lattices.pdf#page=5), bounds the number of positive represented integers up to Y by O(Y/√log(2+Y)). Thus for each center there are at most O(X^(2/3)/√log X) possible norms. Multiply by O(X^(1/3)) centers. Each pair (a,Q) fixes the target, so duplicates can only improve the bound.

## Uniform split-modulus version

Require Q>0 and M|Q, with all prime divisors of M equal to 1 mod 3. Then M is odd, and unique factorization lets us remove exactly the required split factors from an Eisenstein integer of norm Q/4. Conversely one can multiply by a product with norm M. Thus the possible Q are exactly 4M times positive Eisenstein norms before the angular cut. The count of marked pairs and hence the count of distinct targets is at most
```
O(X / (M √log(2+X^(2/3)/M))) .
```
The implied constant is independent of M: only one quadratic form is counted, up to O(X^(2/3)/M).

For fixed M the order in X is sharp for **marked pairs**, not necessarily for distinct totals. Take all a between X^(1/3)/20 and X^(1/3)/10, and represented Q≤a²/2 divisible by M. Every representative then clears both walls (and for large a gives indices at least 2), the displayed totals are at most X, and Bernays gives ≫a²/(M√log X) choices per center. Sum over the indicated interval.

## What must change in a proof

A finite bank of prescribed nonnegative target shifts, even starting with the chart without any split modulus, still covers density zero. In fact a bank covering a positive fraction up to X needs Ω(√log X) such shifts, by the union bound applied to each translated copy. This rules out a fixed finite padding list, not variable supplementary terms, other geometries, or Pollock's conjectures. It complements the [fixed-center obstruction](https://github.com/eliottcassidy2000/math/blob/aa43986cc09ade62a8a2b3c8b618c191a00b80c6/research/shannon-pollock-integral-gaps-every-slope-every-center.md) and the [explicit center-jump failures](https://github.com/eliottcassidy2000/math/blob/f949a0f9193df6f1e58b805d4b056726347398d4/research/gauss-pollock-center-jump-three-gates.md): changing centers does not cure density loss. A separate next question is how much cross-center collisions shrink the set of distinct totals below the marked-pair scale.
