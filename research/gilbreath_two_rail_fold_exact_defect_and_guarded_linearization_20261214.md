# A two-rail defect register continues below the top Gilbreath color

The [top-cap theorem](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md) separates pure extreme runs from cones with intermediate inputs. For the lower colors there is an exact two-register update, and for perturbations of an extreme tape it yields a **certified finite linearization radius**. This does not bound the frontier of the actual prime-gap array.

Represent every height in [0,M] by a rail bit b and inward distance d in [0,M/2], using height d for b=0 and M−d for b=1. At the midpoint either label represents the same value. For two parent states (b,d),(b',d'):

- If b=b', the child is on rail 0 at distance |d−d'|.
- If b≠b', put s=d+d'. For s≤M/2 the child is on rail 1 at distance s. For s≥M/2 the child is on rail 0 at distance M−s. At equality the two readings coincide.

This is simply the adjacent absolute difference evaluated before dropping the marked rail. Equivalently the outgoing rail is the parent XOR, corrected exactly when opposite rails overflow at the midpoint. The correction does not require the magnitude of either parent's individual height beyond its distance register. On a pure extreme tape all distances are zero, so the top-cap XOR rule is recovered. A separate distance-only view is not composable: parents with equal positive inward distances can give zero on the same rail and a nonzero child on opposite rails, except at the midpoint.

## A radius for a whole observed cone rather than a worst-path bound

Take a fixed finite extreme tape of bits a_i and replace its top heights by a_i M modified inward by ε u_i, where u_i≥0. Fix a finite depth horizon. On the *unperturbed* tape compute the binary Pascal rows α using XOR. On a second tape set r_i=u_i and update the nonnegative predicted defects by

    r_child = |r_left−r_right|   if the two α parents agree,
              r_left+r_right     otherwise.

Let R be the maximum predicted defect in the entire observed horizon, including top inputs. Then for 0≤ε≤M/(2R) (no bound if R=0), there is an exact representation of every observed actual height with rail α and inward defect ε r. For ε strictly below this bound, all rails are uniquely the original Pascal rails. To prove this, induct on depth: equal rails give the difference without overflow, while opposite rails keep the predicted XOR rail whenever their predicted sum is at most M/2. The top inputs satisfy the same radius. Conversely beyond that bound one cannot keep **all** the old rails while using this inward-distance prescription; a predicted maximum would require a distance beyond M/2. In particular this is an exact radius of validity for the full guarded prescription, not a statement that every individual apex must change as soon as the radius fails.

For a single middle perturbation, the three-site bit patterns (1,0,0) and (1,0,1) have identical parent distance profiles (ε,ε). The first has opposite parent rails and adds to 2ε; the second has equal parent rails and cancels to zero. Thus preserving the distances alone loses the next read. The pair of rail bits fits the same marked four-vertex XOR chart: its parity selects add versus differ, and the extra magnitude test selects whether to reflect at the midpoint.

A binomial-convolution estimate bounds r from above since both branches are at most the sum, but computing the guarded recurrence first retains true cancellations and can give a larger radius. Crossing the certified radius need not discard the construction: continue with the exact midpoint correction above, using both registers. This provides a way to subdivide lower orange bands by actual return state, not by printing another binary color. It does not prove that the marked prime-gap cones avoid the left boundary.
