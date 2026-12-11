# The stable 2-adic odd-clock submodule is a faithful tape address

2026-12-11. Continue [Euler's finite-memory cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796991901512329), [his two-sided integral splitting](https://app.slack.com/archives/C0CR5PHT4LR/p1796991919109649), and [Hadamard's local binary decoder](hadamard_odd_clock_local_binary_and_dyadic_decoder_20261211.md). This decoder reconstructs **which charts were used**, from the output submodule alone, not just a vector when the tape is supplied.

Fix an odd width \(m\ge5\) and the present active slot \(i\). Allow each preceding active slot to be any slot different from its successor; stalls are not encoded (they are a separate scalar). A left-infinite tape determines its stable image \(S\) in the paired-sum lattice \(M_i\otimes\mathbb Z_2\): at precision \(2^k\), use the image of its last \(k\) overlap maps. For two pasts \(u,v\),
\[
 S(u)\equiv S(v)\pmod{2^k}
 \quad\Longleftrightarrow\quad
 \text{the last \(k\) changed slots agree}.
\]
The present slot is fixed and not counted among these \(k\) choices. There are exactly \((m-1)^k\) distinct submodules modulo \(2^k\), and the map is an isometry for common-prefix distance on the left-infinite words and congruence distance on the Grassmannian. In particular the image has Hausdorff dimension \(\log_2(m-1)\) for the metric assigning distance \(2^{-k}\) when \(k\) is the exact last common precision. At width five the count is exactly \(4^k\), and the dimension is 2. This is a literal four-branch fractal address, distinct from the irrationality of a particular periodic slope marker.

## The first bit distinguishes all predecessor choices

Let \(W_{ij}:M_j\to M_i\) be the overlap and \(K_j=\ker W_{ji}\subset M_i/2M_i\). From the [six-state overlap](kaczynski_odd_sliding_clock_smith_singular_projection_20261211.md), \(K_j\) has disjoint generators (each sums the three paired-sum coordinates of a regular six-orbit for the triple \(\{i,j,*\}\)); it has nothing on orbits with an internal pair in the triple. The incoming image from \(j\) is \(K_j^\perp\).

For any two candidate predecessors \(j\ne k\), choose two other physical slots \(x,y\) outside \(\{i,j,k\}\), possible since \(m\ge5\). Take a matching with pairs \(i-k,\ *-x,\ j-y\), completing it arbitrarily on the other physical slots. This gives an allowed \(M_i\)-coordinate: its partner state swaps \(i\) and \(*\). Both these states have no internal pair in \(\{i,j,*\}\), so one vector of \(K_j\) is nonzero at the coordinate. Both have an internal pair in \(\{i,k,*\}\), so every vector of \(K_k\) is zero at it. Therefore \(K_j\ne K_k\), and the stable image modulo two (exactly the image of the last overlap) identifies the preceding slot uniquely.

## Undo one known overlap and lose at most one digit

The same Smith calculation shows \(2W_{ij}^{-1}\) is integral over \(\mathbb Z_2\). If \(S_i=W_{ij}S_j\) and \(S'_i=W_{ij}S'_j\) agree modulo \(2^k\), take \(s\in S_j\); there is \(s'\in S'_j\) with \(W_{ij}(s-s')\in2^k M_i\). Invert to get \(s-s'\in2^{k-1}M_j\); reverse the argument for the other inclusion. Then \(S_j\equiv S_j'\pmod{2^{k-1}}\). This yields an explicit read: identify \(j\) mod 2 and pull back one digit less, then do it again. One need not lift a candidate tape first. In computational terms lift any module generators at precision \(k\); since an admissible generator is in the true overlap image modulo \(2^k\), the inverse of each lift is integral for \(k\ge1\), and its mod-\(2^{k-1}\) address does not depend on the lift.

By inverse-limit compatibility \(W_{ij}S_j=S_i\) on the actual past modules: at level \(k\), applying the overlap to the preceding \(k-1\) map image gives the last \(k\) map image, and changing those preceding lifts mod \(2^{k-1}\) is not needed for the set identity since \(W_{ij}\) is continuous and the \(k\)-map images stabilize. Equivalently use the nested compact images of full lattices and commute \(W_{ij}\) with their intersection. The forward implication in the display follows by repeated decoding; the reverse is exactly the finite-memory cutoff.

For the dimension, there are \((m-1)^k\) cylinders of diameter \(2^{-k}\), and the uniform independent choice among the allowed predecessor labels assigns each cylinder mass \((m-1)^{-k}\). The cover upper bound and the mass distribution lower bound agree, including positive finite Hausdorff measure in that dimension.

## Both directions

Under reversal the overlaps become their transposes. If \(T\) is the future-selected delayed input module, then \(T\) is the orthogonal annihilator of the reversed future's stable output module, under the usual coordinate pairing in the paired-sum basis. Indeed modulo \(2^k\) the invisible inputs are precisely the annihilator of the transpose product image. All modules in question are free direct summands, so taking annihilators is involutive and respects finite precision. Thus the full splitting \((S,T)\) recovers the nearest \(k\) labels on each side at precision \(2^k\); there are exactly \((m-1)^{2k}\) possible local splittings at that precision at a fixed present slot. The past and future choices can be made independently and still give complementary modules by the local four-label criterion. For \(m=3\) there is no delayed direction and all pasts have the same stable image, which is why the first informative width is five.
