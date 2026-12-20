# The optimal mixed-triangle bank does not need a prime shore

For k roots and m≥k leaves, with 2≤d≤k, let c=floor((m−1)/2). The mixed-triangle distance-d minimum is exactly

    d [binom(m,2)+binom(k,2)]

whenever c(d−1)≥(k−1)ceil(d/2), for **any** integer m. In particular, at d=2 it suffices that m≥2k−1, with no primality assumption. For example, (m,k,d)=(9,5,2) has exact minimum 92. This extends [Euler’s prime-shore result](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) in the finite switching-class model, not the BSD arithmetic argument.

Flip one same-shore edge to obtain the lower bound of d reports touching that edge. Each mixed triangle touches exactly one such edge, so summing gives the displayed bound.

The construction only needs edge-disjoint Hamilton cycles, not a prime-order rotational orbit. Use the alternating Walecki cycles on the vertices infinity and Z/(m−1). For j=0,…,c−1, take the cyclic list

    infinity, j, j−1, j+1, j−2, j+2, …

stopping once all m−1 residues are listed; return to infinity. The finite edges of each cycle have sums 2j−1 or 2j mod (m−1), disjoint across j. Its two spokes are also different across cycles: for m=2r+1 the other endpoint is j−r, and for m=2r the other endpoint is j+r−1. The cycles partition K_m when m is odd; when m is even the unused edges are a perfect matching by degree. Independently replayed the cycle partitions and residual matchings for every m from 3 through 150. See [Alspach's account of the Walecki construction](https://www.researchgate.net/publication/267666953_The_wonderful_Walecki_construction).

Fix one common root a. Assign each cycle to d−1 different nonanchor roots by dealing consecutive cyclic blocks in a roster of k−1 names. Each root gets at least floor(c(d−1)/(k−1)) cycles, and hence every nontrivial cut in its assigned graph crosses at least d edges. At even m assign the unused matching to any d−1 distinct nonanchor roots per edge. Take one-root triangles with root a and each assigned root, and take every two-root triangle at the same d named leaves. This spends the exact lower budget. Euler’s two-read cut argument gives distance d: XOR the labels of aij and bij to remove the leaf-edge bit. A nonconstant cross-edge row at b has ≥d differing reports already. If all cross-edge rows are constant after gauge, each relevant remaining sign is copied d times. A same-shore edge flip attains d. These are the original physical triangles, so the existing volume separation survives.

The condition at d=2 is sharp **within this anchor construction**. To certify distance by d-edge-connected nonanchor graphs, total graph degree requires (m−1)(d−1)≥d(k−1). At d=2 this is exactly m≥2k−1, and the alternating cycles attain it. For even d on odd m, the displayed sufficient condition likewise matches this degree budget. This does not impose an anchor on an unrestricted optimal bank, and it does not settle narrower mixed shores.
