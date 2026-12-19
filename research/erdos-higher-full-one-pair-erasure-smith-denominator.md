# One missing comparison: value, rigidity, and the Smith denominator

This answers the pair-erasure question raised by the [anchor-free all-but-one menu](https://github.com/eliottcassidy2000/math/blob/997e5632ed6807e23a08ff63646519c7fd344d31/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#integer-scope-update-from-the-seminar). Erase exactly one pair inequality for exactly one prime, keeping every channel at every site. There are three distinct outcomes:

| Number of sites | Effect of one pair erasure |
|---|---|
| 3 | The leading optimum strictly decreases. |
| 4 | The leading optimum stays, but the optimum face becomes a nontrivial segment. With exact old denominator 2 the segment contains an integral optimum; with exact old denominator D>2 it never does. |
| 5 or more | Both the leading optimum and its unique optimizer stay exactly the same, including the denominator. |

The denominator statement uses the input-normalized grid in the linked construction, on which half-pair quotas are integers and each baseline coordinate has exact denominator D. No channel or new remainder is added. This is different from the [equal-price new-column repair](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md).

## Proof

Let M=J−I on D+1 obligations. Assume the original common-site mass z*>0 and both the cost dual η>0 and baseline load h=Mz* are marked. The cost vector is Mᵀη. At each site write the load deviation against h; along any retained pair, the two deviations in that obligation must sum to a nonnegative number. A nonnegative edge weighting with incident sum 1 at each vertex certifies that the total deviation for that obligation is nonnegative. At equality every pair given positive weight is tight. All untouched obligations have the positive uniform weighting on the complete graph, and their deviations are all zero: along a tight edge the signs reverse, and a tight odd cycle forces zero.

Call the ends of the removed edge the two end sites; all others are ordinary sites. Write d_i for deviations in the affected obligation.

* At three sites take d=−t at the end sites and +t at the remaining site. Feasibility holds for small t>0 because z*>0 and M is invertible. The total cost decreases by tη_p.
* At four sites weight the four end-to-ordinary edges by 1/2. They certify the same objective, and tightness gives d=−t at the ends and +t at the ordinary sites. The remaining ordinary-to-ordinary edge forces t≥0. The site masses are z*±t M⁻¹e_p, with t in the closed interval from zero until one mass hits zero; positivity at zero makes the segment nontrivial.
* At k≥5 put m=k−2, assign 1/m to every end-to-ordinary edge and (1−2/m)/(m−1)>0 to every ordinary-to-ordinary edge. This is a positive incident-sum-one weighting on *every* remaining edge. Thus all remaining edges are tight. The graph is connected and contains an odd cycle, so all deviations vanish.

For four sites, opposite groups have channel vectors summing to 2z*. Hence an integral optimum requires 2z* integral, which is impossible when any original entry has exact reduced denominator D>2. If D=2, all original entries are positive strict half-integers and M⁻¹e_p has coordinates ±1/2, so t=1 makes both groups integral and nonnegative. On the (5,7,11) bank with z*=(1,11,19)/2 and the erased comparison in the degree-five obligation, the two ends receive (1,5,9) and the ordinary sites receive (0,6,10). Their sum is (1,11,19), and the unremoved ordinary-to-ordinary comparison has surplus two. The removed pair was the only failing comparison. This is a comparison certificate, not an assertion that integer starts realize it.
