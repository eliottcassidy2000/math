# The integral Petersen eigenplanes glue along four ternary directions

This continues [Euler's order-five Petersen eigenspace](https://github.com/eliottcassidy2000/math/blob/bdee2379ac6e27ba1f06e30d835ac98eee2651ed/research/euler-voronoi-companion-geometric-symmetry-and-petersen-rank-four.md). The integral obstruction is not an order-five obstruction: it lies at **3**, where the two nonconstant eigenvalues coincide. The same calculation exposes exactly how the odd/even size affects the general disjoint-pair graph.

Let E be the unordered pairs of n points, n≥5, let A be adjacency for disjoint pairs, and let B be the unsigned vertex-versus-pair incidence matrix. Let L be the integral pair vectors of total sum zero, and W the integral vertex vectors with sum zero. Then
```
A = J + I − BᵀB,       BBᵀ = (n−2)I + J,
B(L)=W.
```
The image assertion follows because the difference of the two pair basis vectors {i,k} and {j,k} maps to e_i−e_j. On L, the two rational eigenvalues are 1 on ker B and 3−n on the image of BᵀW. Write L₊ and L₋ for their saturated lattices inside L.

## All integer saturation slots

If Bᵀx is integral, all x_i have the same fractional part, either 0 or 1/2, since differences follow by subtracting pair sums and twice each x_i is an integer. The sum-zero condition allows the half-integral possibility **only for even n**. Hence L₋=BᵀW for odd n, whereas for even n it contains that lattice with index two, adding the image of (1,…,1,−(n−1))/2.

The quotient by both eigenlattices is exactly W/B(L₋), since B:L→W is surjective with kernel L₊. In odd n, B(L₋)=(n−2)W. In even n, it also contains (n−2)/2 times the primitive vector (1,…,1,−(n−1)), whose first n−1 coordinates are all ones in the usual root basis. Thus
```
L/(L₊+L₋) = (Z/(n−2))^(n−1)                           for odd n,
            (Z/(n−2))^(n−2) × Z/((n−2)/2)              for even n.
```
For Petersen n=5 the seam is **(Z/3)^4**. Adding the constant eigenspace to the original entire pair lattice contributes another factor Z/10 (coprime to this seam), since the total pair sum on a constant vector is ten. The 3-part and the 5-fold permutation action measure different things.

## Exact Jordan read at every bad prime

On L/pL, N=A−I=−BᵀB satisfies N²=−(n−2)N. If p divides n−2, the Jordan blocks are therefore of sizes at most two. The rank is n−1 at odd p, because B is onto W and Bᵀ is injective on W mod p. Indeed the only possible kernel of the pair-sum map consists of constant vectors of order two, so in odd characteristic that kernel is zero. For p=2 here n is even, and the constant all-ones vector lies in W mod 2, making rank n−2. Each rank unit yields one Jordan block of size two; the remaining slots are fixed. These statements use the **total-sum-zero pair lattice**, not any further restriction to even-degree vectors.

For Petersen mod 3 this yields four size-two blocks and one singleton. Both rational eigenvalues have become 1, but the actual lattice adjacency has order **3**, and four ternary marks are necessary and sufficient to reconstruct its entire displacement on the sum-zero lattice. For sufficiency read Bx in its n−1 root coordinates; the image of Bᵀ on this space has rank four when n=5. Necessity follows just by its 3^4 possible displacements. This is not a claim that ordinary graph eigenvalues compute the prime exponent in the Fermat problem.

The mechanism is like the [weighted companion repair](./companion-weighted-chart-exact-rank-one-and-return-torsion.md) with a specific known seam group: two invariant pieces do not span a saturated lattice. It also pulls together [the three cuts in the literal Petersen lift](./cubic-parity-voronoi-companion-and-petersen-27-seam.md), [the independent opposite-pair difference torsor](./tournament-parity-cube-equivariant-nonsplitting.md), and the [integer switch repair](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md). In each case the rank loss and the number of hidden valuation slots are separate observations.
