# Named interval reads: an exact budget for the whole Gilbreath parity row

The archive's [arithmetic tensor concordance](braid-transport-arithmetic-tensor-geometry-archive-concordance.md) distinguishes a projected contraction from its named middle addresses. The [overlap pooling result](gilbreath-staggered-overlap-minimal-interval-pooling.md) computes the cheapest interval bank for **one** weighted target. Here we pool all overlapping targets simultaneously and price one lost read. This uses arbitrary tapes for the lower bound; it does not impose unproved consecutive-prime constraints.

For N raw bits, let t<N be the absolute-difference depth. Each query reads parity of one contiguous interval of the raw tape. Put n=N+1 for the number of prefix-boundary labels, m=t+1, and k the least power of two ≥m. Assume n≥k. For m not a power of two, the *entire named row* of N−t outputs requires exactly
```
n − k/2  queries without erasures;
n        queries with one announced erasure (fixed bank, distinct intervals).
```
If m=k, the noiseless cost is n−k, exactly the number of targets, because each target itself is one interval read. The formulas concern one row, not separate single-apex guarantees pasted together.

## Exact graph and tensor criterion

Let P_j be the parity of the raw prefix of length j, with P_0=0. A query joins named boundaries a,b and gives P_a+P_b. Modulo two absolute difference is addition, so row t uses the convolution (1+X)^t on the raw tape. In prefix coordinates its rows are the translates of (1+X)^m. A query graph recovers the whole row iff the indicator of **every** component is annihilated by that convolution. Indeed an independent constant may be added on each component without changing any reports, and no other ambiguity remains. For the anchored component, annihilation follows from all others and the fact that the all-ones vector is annihilated.

The annihilated binary sequences are exactly the restrictions of the period-k kernel of (1+X)^m: the recurrence determines the next bit from any m consecutive bits, backwards as well as forwards, and its k-th difference vanishes since (1+X)^k=1+X^k in characteristic two. A basis on one period is binom(j,i) mod 2, 0≤i<m, by Pascal's identity and the triangular initial values. By Lucas these are the product monomials in the named binary address bits with mask i. This is the finite tensor behind the graph test, not just a count of independent outputs.

If m<k, every function in the kernel has even weight on a full period: the full address monomial (mask k−1) is absent, and all proper monomials sum to zero. Hence each nonempty query component must occupy at least two residues modulo k and must contain every occurrence of its residues. At most k/2 components are possible. This is attained by pairing residues j,j+k/2: the indicator depends only on the lower address bits, all of whose monomials are present because m>k/2. Take a tree in each such component. This proves n−k/2. It is also a noiseless worst-case lower bound for adaptive reads: on the zero transcript the same component ambiguity must vanish. When m=k the kernel is the whole period-k space; single residue components attain n−k, or use the explicit interval of length k for each output.

With one erasure and m<k, every boundary must have degree at least two: a boundary isolated by erasing its only incident edge would give a singleton component, impossible. Thus at least n distinct intervals are needed. Use the preceding pair-of-residue components, merge any size-two components with each other or with a larger one until all blocks have size at least three, and put a simple cycle on each merged block. Their union indicators still belong to the kernel, and deleting one edge preserves connectivity. This attains n. The degree lower bound here is for a fixed bank, not an adaptive erasure strategy.

## Actual prime meaning and the height that remains

On the prime difference tape 1,2g₀,2g₁,…, where the g's are odd-prime half-gaps, the non-wall part of row t is exactly twice the difference row on the g tape. Thus the theorem applies to *bulk residues modulo four* using raw half-gap interval parity. The wall is different: the [positive Pascal telescope](gilbreath-positive-pascal-carry-cones.md) has only one potentially odd overlap position per row, the comparison at the named wall. Modulo four one must add its accumulated carry to the seed contribution. None of the parity budgets constrains wall magnitude.

There is a stricter information barrier even if a proposed certificate keeps every comparison sign. On an arbitrary long finite seed choose a_i=M·3^i with M sufficiently large and a second seed obtained by adding 2^h to only the first entry. Both are positive and all their comparison signs remain the same through the given depth: the unperturbed differences are M·2^d·3^i and the perturbation lives only at the leftmost position, changing by sign but not magnitude per step. The raw tapes agree modulo 2^h and the two marked wall outputs differ in absolute value by 2^h. Thus full comparison signs plus any fixed raw precision do not certify unit wall height over arbitrary tapes. To transfer to Gilbreath one needs actual consecutive-prime constraints or absolute magnitudes at the seam, not a further projected carry census.

The historical [tournament XOR/Rule 90 overlap](four-vertex-tournament-xor-rule90-overlap.md) supplies the binary transfer. The new part is the exact shared-address budget for a whole row: component pairing and the erasure cycle are incompatible with treating each target as a separate contraction.


## Short windows and an exact erasure formula without the full-period hypothesis

For m<k and n<k put h=k/2, l=m−h, and s=n−h, so 0<l<s<h. Write q for the number of positions j∈[0,s) **not** covered by any interval [b,b+s−l−1], where b runs over the binary submasks of l. These are exactly the unit vectors in the length-s kernel of the l-th binary difference. Then
```
noiseless cost  = s−q;
one-erasure fixed cost = max(3,2(s−q)).
```
In the second line n≥3 automatically for these short, nonpower windows. The no-erasure formula above for n≥k and the one-erasure formula n still apply there.

To see this, write a kernel word on the two high-bit halves as (F,F+G), with F arbitrary on h positions and G in the low-address binomial code using masks <l. Only the first s paired positions and h−s unpaired first-half positions are observed. The unpaired positions may be separate singletons. Within a pair, either both entries belong to one component or contribute a 1 to the difference G of that component. A single endpoint can be its own component exactly when its unit vector lies in the truncated G code, which is exactly the q test from the translated binomial masks. At every other pair neither endpoint can be singleton. The optimum separates both endpoints of each eligible pair and ties each remaining pair, attaining h+q components and cost s−q. For one erasure, the 2(s−q) indispensable vertices each need degree ≥2. If there are at least four, take a single cycle on them: their joint indicator is the sum of the neutral pairs. If there are exactly two, add an unused singleton vertex and form a triangle, which is both necessary and sufficient.

For a power-of-two m=k, a residue class of prefix boundaries contributes indispensable vertices exactly when it occurs at least twice. If R is their total number, the one-erasure fixed cost is max(3,R) whenever n≥3, by the same degree-versus-cycle proof; when n=2 the single possible interval cannot survive erasure. Here R is always positive since t<N. 

A finite exact set-partition replay checked all 33 nonpower cases through 12 prefix labels: it maximized the number of zero-signature components over *all* partitions, not merely the proposed pairings. The argument itself gives all sizes and depths.
