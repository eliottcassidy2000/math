# Exact rank of any Hasse mask on every affine subfield chart

The [periodic-mask pinning theorem](https://github.com/eliottcassidy2000/math/blob/e9a9663b4af21831126f087170b3e08b71c44c7c/research/witt-periodic-hasse-fiber-norm-distance-and-root-pins.md) obstructs arbitrary root pins by testing a subfield line. For **any** free digit mask S⊆{0,…,f−1}, and **any** affine chart u+v·F_(p^g) inside F_(p^f) with g|f and v≠0, the entire restriction rank is explicit. It does not depend on u,v. This also computes rank on a shorter set of pins whenever the folded exponents fill an initial interval.

Write Q=p^g, and let m_j count positions in S congruent to j mod g. Define the folded set
```
D_g = {red_Q(Σ_(j=0)^(g−1) z_j p^j) : 0≤z_j≤(p−1)m_j},
red_Q(0)=0,  red_Q(k)=1+((k−1) mod (Q−1)) for k>0.
```
The rank on the whole affine chart is exactly **|D_g|**, and on an arbitrary specified subcollection of its points the restriction reduces, up to its marked affine change of labels, to evaluation of the monomials X^d with d∈D_g. In particular if |D_g|<Q, any chosen |D_g|+1 sites on the chart are an obstruction to universal pinning (whether or not holes remain in D_g).

## Why affine translation does not cost extra symbols

The root-polynomial perturbation space is spanned by X^k with base-p digits zero off S. For any allowed k, the expansion of (u+vX)^k in characteristic p has support only on allowed exponents: Lucas's rule requires each output digit to be no larger than the input digit. The leading coefficient v^k is a unit, so the whole substitution acts invertibly on this space. Thus its image on u+v·F_Q is precisely the ordinary restriction image on F_Q, transported by the chart labels. If local polynomial values are converted into root digits, the additional multiplication at each named site by a nonzero scalar leaves all ranks unchanged.

For a positive exponent, restriction to F_Q reduces modulo Q−1 with representative in [1,Q−1]; the exponent zero stays different even when the positive exponent is a multiple of Q−1. Folding the base-p digits at period g gives the displayed set since every integer between zero and (p−1)m_j is a sum of m_j allowed digits. Reduced monomials are independent as functions on the whole F_Q because all have degree <Q.

## Periodic and nonperiodic examples

In F_729 take free positions S={0,2,4}, with p=3 and f=6. This mask is equally spaced, but the next example need not repeat: S={0,1,4}, whose three positions project differently to F_9. At g=1, all project to zero, so rank is 3; that chart is saturated and is not a veto. For S={0,2,4} at g=2 the folded exponents fill [0,6], on *every* affine F_9 chart. Thus the 27-dimensional local fiber restricts there to a seven-dimensional Reed–Solomon space: 8 arbitrary pins fail, and 7 arbitrary pins work even without assuming the sites lie on a common chart. Indeed the product argument assigns up to two unwanted sites to each of the three factors X^(3^i)−a^(3^i).

For the nonperiodic S={0,1,4}, take g=3. Positions 1 and 4 both land at exponent weight 3, while position 0 lands at weight 1. The folded exponents are precisely [0,14], so every affine F_27 chart carries a length-27 Reed–Solomon restriction of rank **15**, compared with ambient dimension 27. This demonstrates an obstruction at 16 named pins and gives exact reconstruction on each such chart using any 15 of its named sites. It does not assert that 15 arbitrary sites in the larger field always work.

A chart rank is an exact local observation budget, not a height inequality or cross-prime descent.
