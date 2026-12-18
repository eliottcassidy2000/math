# The chorded staircase: the circle error lives in a marked tournament word

Let O be the center, (R,0) and (0,R) the ends of the drawn quarter-circle, and (x,y) the rectangle corner on the arc. The pictured inner segment b joins (x,0) to (0,y). Consequently b²=x²+y²=R². The new chord d has length √2 R and line X+Y=R. The quadrangle with boundary lengths a,b,c,d lies between that chord and the old parallel-axis broken line; its two oblique sides are parallel only when a=c. Indeed a=R−x and c=R−y. The staircase below is the lattice region bounded by the **outer** chord, not the line of the inner segment.

## Gauss counting is a marked inversion count

For a positive integer R, in the strict octant 1≤i<j count W(R) pairs with i²+j²≤R², and C(R) pairs with i+j≤R. These are half-staircases with height given by the square-root or linear floors. Exact boundary bookkeeping gives
```
G(R) = 1 + 4R + 4 floor(R/√2) + 8 W(R),
C(R) = [R(R−1)/2 − floor(R/2)]/2 = floor((R−1)²/4).
```
Here G(R) counts all integer points in the closed disk. The origin has one copy, the positive axes and the positive diagonal have four, and strict interior-orbit points have eight. Thus the region between the chord and arc has exactly W(R)−C(R) strict-octant points. With E(R)=G(R)−πR² the exact remainder after subtracting the two areas is
```
[W(R)−C(R)]−(π/8−1/4) R²
   = E(R)/8−(1+4R+4 floor(R/√2))/8 + R²/4−floor((R−1)²/4).
```
The linear boundary terms must stay; the raw chord deficit alone is not the Gauss error. At R=25 the chord octant contributes 144, the circle octant contributes 224, and G(25)=1961.

Put labels 1,…,n in their natural order and direct i→j for i<j just when a pair threshold is passed (e.g. i²+j²≤R² or i+j≤R), otherwise j→i. Every such tournament is transitive: for i<j<k the passing statuses of ij, ik, jk are nonincreasing, so neither directed 3-cycle fits. Its unique Hamilton order has exactly binom(n,2) minus the passing-pair count inversions relative to the original numerical labels. In particular there is an exact marked Gauss count at n=R, but if the original numerical order is forgotten the Hamilton count is always one. This is a limitation of the monotone dictionary, not progress on the [conjecture about possible tournament Hamilton-path counts discussed by Chan and Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Shell crossings commute; one defective arc does not

Hold n fixed and sweep either threshold from none to all. The initial order is reversed and the final order is natural. Each unordered pair changes orientation exactly once, and any shell changes a matching: two pairs sharing a number have strictly different values of the sum (or square-sum) threshold. Because both tournaments are transitive and all other comparisons at the endpoints stay unchanged, each pair changed in a shell must be consecutive in the total order. Thus the square shells and straight-chord shells give two ways to schedule adjacent swaps in a reversal of n labels.

More is true: they are in the **same commutation class**. On any triple i<j<k, the three crossing events occur in exactly the order ij, ik, jk in both sweeps. Put those shared event precedences in a partial order. Any two linear extensions are connected by swapping consecutive incomparable events (bring the first desired event left, then induct). Incomparable events have disjoint endpoints; since consecutive crossing changes are adjacent swaps, disjoint endpoints make the two swaps commute. Within a tied shell the order is likewise immaterial. This is a concrete coherence comparison: the schedule preserves the absolute labels of the swap events, while an area census forgets which events have happened. It does not require identifying the two lattice shapes.

To see what the scalar count cannot do, take the transitive Hamilton order and reverse a *single* arc between ranks r<t. If t=r+1, this just swaps the ranks and leaves one path. Otherwise the Hamilton count becomes 1+2^(t−r−1). An unchanged path is necessarily the original sorted path; a path using the new backward arc splits at that arc into an increasing prefix ending at t and an increasing suffix starting at r. Labels before r and after t are forced, and each intervening label can go on either side. Thus the same one-cell Hamming defect can give 1,3,5,9,… paths, depending on its retained rank gap. This is a restricted construction, not a census of all odd counts.

## The signed Collatz octant

The [signed multiplication-table wedge](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md) is 1≤i≤j≤K with K=(4u+s−1)/2. Its first-hit test for a fixed start n retains the named diagonal label k=2n+(s−1)/2. Put a disk at the integer radius R(u)=ceil(√2 K). The disk octant has exactly the same marked diagonal boundary, since floor(R(u)/√2)=K. Thus this *one coordinate* matches exactly: the named disk point (k,k) survives iff u≥n. The two full shapes and their off-diagonal cells are different. A lattice-point error averaged over labels supplies no trajectory or first-drop estimate.

The mechanism imports the [marked-register comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md), [odd cycle versus geometric shape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), and the named Collatz wedge above. Next test: choose *two* nonmonotone marked defects and classify whether their directed Hamilton counts depend only on their individual rank gaps or also on the order of their four endpoints.
