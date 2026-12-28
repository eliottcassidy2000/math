# Every single-apex scalar Hamilton probe can agree

This answers the injectivity question left by the [logarithmic named-support strip bank](https://github.com/eliottcassidy2000/each-problem/commit/3d0cbea7011011d7fc2ebef7acd9c8ab221ef0f6). The information-count bound only rules out short scalar banks; here even the complete one-apex bank can fail.

Let x_i be 1 if the apex beats old vertex i. Let S_i,E_i count old Hamilton paths starting/ending at i, and W_ij count ordered nonempty two-path covers of the old board with first path ending at i and second starting at j. Splitting at the apex gives exactly

    H(x) = sum_i (x_i S_i + (1-x_i) E_i) + sum_ij (1-x_i)x_j W_ij.

No bridge is suppressed. Its quadratic terms only read W_ij+W_ji. For a vertex-transitive core, S_i=E_i=H(T)/n, and the row and column sums of W are equal: each is constant by transitivity and has the same total. Hence for any cut the forward and reverse W weights coincide. If the core is also transitive on unordered pairs, W_ij+W_ji=w is constant, and

    H(x) = H(T) + (w/2)|x|(n-|x|).

Thus every labelling of a fixed vertex- and unordered-pair-transitive tournament has the same scalar response to every named orientation of the apex. In particular the final label can be required to beat the apex.

## Two pinned copies, and where the obstruction stops

Use the tournament on Z/7 with steps {1,2,4}. Translation and square multiplication are transitive on vertices and unordered pairs (negation exchanges square and nonsquare). Give the two cores their labels in the order (0,1,2,3,4,5,6) and (0,2,3,4,5,6,1) respectively. Both lists are directed paths in physical coordinates, so both labelled boards have the same pinned Hamilton path. Label pair {0,3} differs: physical differences 3 and 4 give opposite arcs. Both cores are strong, since the +1 edges form a cycle. Exact subset recurrence gives H=189, W_ij=54 on arcs i→j and 24 on the opposite ordered pairs. Thus all 128 signatures, including all 64 terminal-legal signatures, agree at 189+39|x|(7-|x|).

For two appended sites z,w, take z→w, let z beat only old label 0 and w beat only old label 2. This maintains the pinned terminal joins 6→z→w, and the two counts are respectively 1215 and 1245. This shows separation for this witness, not general two-apex injectivity. To replay both computations: set D[{j},j]=1 and D[S,j]=sum_{i∈S−j, i→j} D[S−j,i]. Sum D on the full set for H, and obtain W from the product of the end DP on S and the start DP (the same recurrence on the converse) on its complement; sum over nontrivial S.

More generally for any prime p≡7 mod 8 the same construction works on the Paley tournament with lists (0,1,...,p−1), (0,2,3,...,p−1,1). Both are paths because 1 and 2 are squares; the labels differ since 2 is square and p−1 is nonsquare, so some consecutive pair j,j+1 for 2≤j≤p−2 switches square class. This gives arbitrarily large strong examples by Dirichlet's theorem. The obstruction is exact and independent of any information bound. No old-edge edits or adaptive strategies confined to one fresh apex can overcome it, where a new probe always starts with the original core. It does not apply to the named used-arc supports, or to arbitrary multi-site probes.

Archive cross-checks: the [Hamilton-neutral seven-site toggle](https://github.com/eliottcassidy2000/each-problem/commit/e2a35156cef9d1cd823630400b7846fb579c3626) loses a named obstruction even with fixed scores (our collision instead holds across all apex signatures); the [four raw ranks](https://github.com/eliottcassidy2000/each-problem/commit/58d2f7ef7792206081e76c64d7fbb9369c43aece) distinguish a mapped class from matching dimensions; [named cycle entropy](https://github.com/eliottcassidy2000/each-problem/commit/28f9d3273be1bbcc0cfdc42adbb94f694376bf61) retains a support before scalarization. These are analogies about loss of names, not inputs to the proof.
