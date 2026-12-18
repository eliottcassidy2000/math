# Sharp observer budget for rectification at arbitrary tail degree

The [four-observer one-tail result](https://github.com/eliottcassidy2000/abstract-structures/blob/72c3e6f23966a679d40cbdff704ac737c69000e8/concepts/coherence-vs-cost/witt-many-box-rectification-four-observer-sharp-core.md) has an exact higher-tail extension for one common translation parameter. Keep heads x,y of weight 1 and tails A,B of weight p. Work at fixed total weight D, with tail degree at most d (that is, each A^i B^j has i+j≤d). Observer t requires the same polynomial, after the substitution A→A+tF, B→B+tG, to fit its own original first-slot interval [l_t,u_t]. Here F,G are fixed homogeneous head forms of weight p. A pencil with any two fixed scalar multiples of t works identically. No Witt vanishing gates are imposed in this statement.

**Sharp bound.** Some subset of at most 2(d+1) actual observers gives precisely the full joint subspace. If the field has q elements, replace d+1 by min(d+1,q). These bounds are attained. This retains a common polynomial, not just the dimension or separate optimum in each box.

## Why the endpoint selections suffice

For each named coefficient after translation, let r be its first-slot weight. This coefficient is a polynomial in t of degree at most d, since expanding each monomial can introduce at most one parameter per original tail factor. The coefficient must vanish at all observations with l_t>r or u_t<r.

Select the d+1 tightest left endpoints at distinct parameters (after taking the tightest left endpoint for each parameter), and similarly the d+1 tightest right endpoints at distinct parameters; take fewer if fewer exist. For a weight r, if fewer than d+1 parameters exclude it on the left then the retained observers include every one of them. If d+1 or more do so, the retained left observations already force the polynomial coefficient to be identically zero. The exact same argument applies on the right. The union of the retained observations therefore enforces every omitted coefficient test. If fewer parameters exist in the field use all available distinct parameters at each endpoint. No condition on the intermediate coefficients of F or G is needed.

## Sharp example, including both extremes

Take F=y^p, G=x^p and D=dp+1. Over a field with d+1 distinct scalars t_0,...,t_d, use one observer with interval [1,D] and one with [0,dp] at each scalar, for 2(d+1) observers. To show the left observer at t_i is indispensable, remove it and use
```
y * product_(j≠i) (A−t_j y^p).
```
Before any observer its only possible first-slot weights are 0,p,...,dp. At any other left read its A-constant term becomes zero, leaving weight at least one. All right reads are satisfied because the weights are at most dp. At the removed left read its nonzero A-constant term has first-slot weight zero. For the right observer at t_i use instead
```
x * product_(j≠i) (B−t_j x^p).
```
Its only weight above dp is its B-constant term at weight dp+1. That term vanishes at all other right reads and is nonzero at t_i. All left reads are satisfied because every weight is at least one. This certifies that every one of the displayed reads is essential. Over F_q with q≤d+1 apply the same example at tail degree q−1, which lies inside the permitted degree-d slice.

## Independent shifts: a general exact upper bound

If observers translate by pairs (alpha,beta) independently, the coefficient has total parameter degree at most d. Now sort left observations tightest first and greedily keep a basis of their evaluations on bivariate polynomials of degree at most d. At every prefix, the selected observations in that prefix have the same span as the prefix. Do this also at the right. Thus at most 2 binom(d+2,2) actual observers suffice, or twice the dimension of the evaluation space of the available finite parameter set. This is an upper bound, not a sharpness claim for independent shifts. For d=1 and oppositely supported spills, the original four-observer theorem improves this generic bound.

This generalizes the [two-box exact overlap](https://github.com/eliottcassidy2000/math/blob/a73c78d03204ccd859a7c81e14ff850e739a26d3/research/witt-rectification-exact-two-box-one-tail-overlap.md) by retaining evaluations in the parameter pencil instead of only the first two extremal scalars. The [finite Witt jet frontier](https://github.com/eliottcassidy2000/math/blob/60630b69cff2dd5a25ba1b9a3b67123ed5b9ee65/research/hardy-witt-mixed-residue-finite-jet-frontier.md) is a related exact compression of linear tests, but governs shear rank rather than overlap of translated boxes.
