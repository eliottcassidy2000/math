# The right-angle handoff and cube use complementary rotations

This extends the [square-sum component handoff](../square_sum_cube_defect_packets_20261204/README.md) and the [two cube clocks](../pythagorean_cube_clocks_20261204/README.md).

## Two components, one transfer

To compare old vertex counts with new edge counts, a tree with v old vertices and l attached leaves reports v−1+l edges. Splitting the two leaf allowances as (1,1) would preserve old labels x,y. Reassigning them by h gives outputs (x+h,y−h) and changes the squared norm by 2h(h+x−y). Hence an exact change preserving both total and squared norm is either h=0 or h=y−x, which is the swap. When x=3,y=4 it takes h=1, and the third component of size 5 keeps its one leaf. This explains the (2,0,1) leaf budget from a norm condition. With exactly two leaves at the two changed components, the nontrivial move is possible only when their sizes differ by one.

For x²+y²=c² encode z=(x+iy)/c. Swapping the legs is S(z)=i conjugate(z), a reflection. Cubing is C(z)=z³. They are not the same map (one is an involution, the other has degree three). But their action on each input is a rotation relative to that input. The two multipliers are

    C(z)/z = z²,
    S(z)/z = i/z² = [2xy+i(x²−y²)]/c².

They multiply to i, so the turn made by the handoff is the complement of the turn made by cubing, modulo a full turn. If theta is the input angle, the turns are pi/2−2theta and 2theta respectively. In particular the two moves share the same double-angle triangle |x²−y²|,2xy,c². The cross terms in complex cubing and the coordinated plus/minus transfer are concrete ways of retaining the norm, unlike separate powers or separate edits.

For (3,4,5), the multipliers are (−7+24i)/25 and (24−7i)/25. Thus (7,24,25) measures the actual handoff from (3,4) to (4,3); 7 is not just joined to the graph by a count coincidence. Another prior triple gives the example (20,21,29) → (41,840,841) as its double-angle triangle. The gap between the new hypotenuse and new even leg is c²−2xy=(x−y)². This lands exactly on the consecutive-hypotenuse branch iff the input legs are consecutive, a negative Pell equation (x+y)²−2c²=−1. Among the positive nondegenerate consecutive-hypotenuse inputs (t,(t²−1)/2,(t²+1)/2) with odd t≥3, only t=3 also has consecutive legs. Nothing in the rotation identifies a tournament Hamiltonian-path obstruction at 7.

## Three components: when the same moments no longer force permutation

Preserve three components and spend three leaves, so the total of the new edge counts equals the total of the old vertex counts. Up to relabeling the possible leaf budgets are (1,1,1), (2,0,1), (3,0,0). The second is exactly the swap test above. The third sends (u,v,w) to (u+2,v−1,w−1); the second moment is preserved iff v+w=2u+3. For (3,4,5) this gives the permutation (5,3,4). But (2,2,5) gives (4,1,4), and (3,2,7) gives (5,1,6), both nonpermutations. These are abstract tree handoffs, not claimed square-sum charts.

To see the reflection, remove the total by sending (u,v,w) to alpha=u+v omega+w omega² with omega a primitive cube root of unity. Its norm is [3(u²+v²+w²)−(u+v+w)²]/2. The three-leaf edit sends alpha to alpha+3. The norm test becomes Re(alpha)=−3/2, on which alpha+3=−conjugate(alpha). Thus a fixed norm and total pin down an invariant circle, not necessarily the original multiset. At the (3,4,5) shell the sum-12, square-sum-50 integer triples are exactly its six permutations, since deviations from 4 have zero sum and squares summing to 2; the examples above are larger shells. This is a clean version of the distinction between a protected local swap and a genuinely new three-component state.
