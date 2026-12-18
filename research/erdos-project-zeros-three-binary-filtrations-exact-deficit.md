# Three binary filtration laws: exact repair at arbitrary ranks

**PROVED** for three two-jump filtrations on one finite-dimensional vector space. This extends the [three-line gluing obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baa95328a4c641565856ae8bcff8c132e9195df8/sources/heraclitus-project-zeros-pairwise-filtration-law-gluing-obstruction.md) beyond fair signs. The [original Lean interface](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean#L21-L23) reads each pair's upper-rectangle mass as an intersection dimension; it does not assert simultaneous gluing.

Let n be the dimension, r_i the dimension of the nontrivial upper step U_i, and r_ij=dim(U_i∩U_j). Use unnormalized mass n until converting to total variation. Set
```
Δ = max(0, r_1+r_2+r_3−r_12−r_13−r_23−n).
```
Then exact simultaneous pair-law gluing exists iff Δ=0. The smallest worst-pair total variation among glues with unchanged one-variable laws is 2Δ/(3n). If all atom masses must be integers on the original dimension scale, the sharp cost is 2 ceil(Δ/3)/n.

## Joint table and exact repair

A candidate joint law has eight atoms. If the three pair upper masses are a_ij, the only free atom is the triple upper mass z. Nonnegativity is equivalent to
```
max(0, a_12+a_13−r_1, a_12+a_23−r_2, a_13+a_23−r_3)
 ≤ z ≤
min(a_12,a_13,a_23,n−sum r_i+sum a_ij).
```
At a=r each lower expression involving i is at most the three pair upper bounds: for the missing pair use dim((U_i∩U_j)+(U_i∩U_k))≤r_i and dim(U_1∩U_2∩U_3)≤r_jk. Also the last upper candidate minus that lower expression is n−r_j−r_k+r_jk≥0. Thus the only possible obstruction is the last upper candidate being negative, giving Δ.

If Δ>0, every approximate glue must increase the sum of pair upper masses by at least Δ because its 000 atom and its 111 atom are nonnegative. With marginals fixed, changing one upper mass by δ changes all four cells by equal magnitude |δ|, so its total variation is 2|δ|/n. To attain the lower bound, add Δ/3 to every pair and take z=0. More generally, any nonnegative increments δ_ij totaling Δ work with z=0: the original lower expression at i is already at most −Δ, and adding δ_ij+δ_ik≤Δ leaves it nonpositive. All pair upper bounds stay nonnegative and the last upper bound becomes zero. For integer atoms use three increments as equal as possible. Their maximum ceil(Δ/3) is forced, and all constructed cells are integral. At the unrestricted optimum shape, if 3 does not divide Δ, the smallest common integer scale factor that attains the same normalized error exactly is three.

## What the repaired pair law still cannot remember

If E=dim((U_1+U_2)∩U_3)−dim((U_1∩U_3)+(U_2∩U_3)), the distributive defect, then
```
Δ = max(0,E−dim(U_1∩U_2∩U_3)−codim(U_1+U_2+U_3)).
```
This follows from the sum/intersection dimension formula. Thus even exact pair-law gluing can conceal failure of simultaneous splitting by a common basis: take three distinct lines in a plane and add one unused dimension to the ambient space. Now Δ=0 and the law glues by putting one unit on each of the three one-hot atoms. Yet a basis cannot simultaneously split the three lines: it would require three distinct independent basis directions inside the old plane. The ambient spare dimension repairs the probability table without repairing that missing linear compatibility. This is not an absolute-shtuka construction or a claimed error in Lean.
