# Uniform tower displacement probes with missing or corrupted reads

Use the actual probe family from the [uniform displacement bank](./erdos-automorphism-tower-uniform-displacement-probe-budget.md). A probe sends a bank address (v,e) to Bv+ecz in the d-dimensional center Z; z is the nonzero marked seam direction and dim V=m. Write k₀=max(d,m+1). A robust bank of r probes continues to span Z at every nonseam address after any two announced missing locations, and its response to x=(0,1) remains nonzero after the same losses. Equivalently, every nonzero scalar read at a nonseam address has Hamming weight at least three, and the seam response has weight at least three. With that distance, any scalar center evaluation at a fixed address can instead be recovered in the presence of one unannounced wrong read.

**Exact answer wherever the clean bound k₀ is attained.** Put
```
L(k)=min { r : r+1 ≤ 2^(r−k) }.
```
The exact two-loss (or one-wrong) budget is L(k₀). Thus with the rank-seven center it is **11** for 1≤m≤4, and L(m+1) for m≥7. The [seven-probe rank-four witness](./littlewood-tower-seven-uniform-probes-bank-rank-four.md) supplies the clean endpoint in the fourth case. For m=5,6 the bounds are 11 to 12. For one announced loss, the exact budget is one more than the optimal clean budget, even in the unresolved range.

## Lower bounds

At any fixed nonseam address, apply each linear functional on Z to the response sequence. The resulting binary linear code has dimension d and minimum distance at least three. Independently, fix a functional λ with λ(z)=1. The map (v,e)↦(λ(B_i v)+e c_i)_i has dimension m+1 and minimum distance at least three: every nonzero input is either a nonseam address, where spanning forbids a zero word after losses, or the seam itself. Sphere packing with radius one now gives 2^k₀(r+1)≤2^r. The same conditions arise if requiring unique scalar recovery after one wrong read; two words of distance at most two have a common radius-one received word.

## Construction on the actual probe family

Start with any clean bank of size k. It gives all the scalar codewords required above with weight at least one. Encode the list of probe answers by a single binary linear [r,k,3] encoder. Each encoded answer is a sum of whole Z-valued answers, hence is another actual probe: linear maps B and seam flags c add within the joint action kernel. Every required nonzero scalar word now has weight at least three. Use r=L(k). With t=r−k, a parity-check matrix consists of any r distinct nonzero t-bit columns including a basis: r≤2^t−1, and full rank leaves dimension exactly k. This gives the upper bound, including 12 for k=8 versus 11 for k=7. The same encoder corrects one corrupted whole Z-valued answer: each coordinate sees at most one corrupted bit.

For one loss, any robust bank loses one probe to give a clean bank. Conversely, append the sum of all probes in a minimum clean bank. The original probes are linearly independent as elements of Hom(V,Z)×F₂, since a dependent probe could be deleted with all response spans and seam visibility preserved. Thus when k≥2 the appended probe is new; any single missing answer is recovered from the parity equation. For the two-loss bounds above the encoder can also use distinct probe combinations. Indeed with an independent clean bank, a repeated or zero output coordinate would arise only if the row space of the parity-check matrix contained a vector of weight one or two. At minimal r=L(k), k≥7, if t=4 then any nonzero functional on the check columns has weight at least r−7≥4; if t≥5, minimality gives r>2^(t−1), which alone gives weight at least two. In the latter case choose the r columns to include all the unit vectors and all vectors of weight two: each nonzero functional then gives at least t evaluations equal to one (a support of size h gives h+h(t−h)≥t). The required t(t+1)/2 columns fit because t≥5 and r>2^(t−1). Fill the remaining positions arbitrarily with unused nonzero columns.

This is a noisy observation bound on the marked bank, not a computation of which middle automorphisms lift.
