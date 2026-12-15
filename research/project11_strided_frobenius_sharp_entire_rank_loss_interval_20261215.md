# Every allowed strided Frobenius rank loss occurs

This sharpens [the trace-rank bounds](https://github.com/eliottcassidy2000/math/blob/8545f32205183c57cb7450eabfab0a3346e2293e/research/project11_strided_frobenius_trace_rank_bounds.md) for the coefficient-space model of the Project 11 descent. It is not a claim that the Lean construction produces arbitrary packets.

Let F=F_p, E=F_(p^g), g>1, and L/E have degree at least s. For a packet of r ordinary independent coefficients with E-span rank s, put k=r−s. The loss d after a saturated stride is the F-rank of the scalar-expanded E-relation space, and it lies in
```
ceil(gk/(g−1)) ≤ d ≤ min(r,gk).
```
**Every integer d in this interval occurs**, over every F_p. If k=0 take E-independent coefficients, so d=0.

For k>0 set l=d−k. The inequalities are exactly l≤(g−1)k and k≤(g−1)l, together with d≤r; both k,l are positive. We build a k-dimensional E-space R inside E^d on disjoint coordinate blocks, with R∩F^d=0 and R^⊥∩F^d=0 (dot product over E). The second condition says its scalar-expanded rows have full rank d.

On a block of size b∈[2,g], take a vector u with F-independent coordinates in E. The E-line Eu has no nonzero F-vector: such a vector would force all coordinates of u into one F-line. Its orthogonal hyperplane has no nonzero F-vector by coordinate independence. Thus either the line or its orthogonal is a valid block, with respective dimension/codimension (1,b−1) or (b−1,1).

If k≤l, write l as a sum of k integers drawn from 1,…,g−1, and take k line blocks with those codimensions. This is possible by the inequalities. If l≤k, write k as a sum of l such integers and take l hyperplane blocks. Append r−d zero relation coordinates. Now R⊂E^r has dimension k, meets F^r only in zero, and has expanded rank d. Embed the quotient E^r/R, of dimension s, E-linearly into L. The images of the r coordinate vectors are the desired coefficients: ordinary independence comes from R∩F^r=0, E-span dimension from the quotient, and exact prime-field survival r−d from the scalar-expanded test. Independent prime-field polynomials can name the positions.

This construction exposes why the quadratic case is rigid while higher fixed-field degrees allow a genuine interval. For example at g=4, r=6, s=4, each loss 3,4,5,6 is possible, so the same two measured ranks can leave anywhere from three to zero surviving prime-field directions. Neither favorable loss nor this entire model spectrum gives a common integral witness across primes.
