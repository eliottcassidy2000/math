# Two-cycle cut partition extrema for partial tournament switching boards

Ordered crypto-note circle 26/223, directory 000208 (source README, pinned a9d52cd52f439085d5bcb306a8c318cd258878e9). Independent graph geometry from the idea of weighted arrows and cancellation, not an extension of a cryptographic protocol.

Let G be a connected simple n-vertex graph, m=n+1 (n>=4). Restrict tournament vertex switches to these m named arcs. The binary cut vectors form a space of dimension n−1. For 0<rho<1 let Z_G(rho)=sum over distinct cut vectors c of rho^|c|, and t=(1−rho)/(1+rho). Then

Z_G(rho)=2^(n−1)((1+rho)/2)^m P_G(t),

where P_G(t)=sum over even edge sets F of t^|F|. Indeed, average each edge expression ((1+rho)/2)(1+t s_i s_j) over independent uniform vertex signs; a term survives exactly if every vertex degree of F is even. Every cut has two sign preimages.

**Theorem.** For every such G and every 0<t<1,

1 + sum_{j=1}^3 t^(m−l_j) <= P_G(t) <= 1+2t^3+t^4,

where l_j=floor((m+j−1)/3). Both endpoints are sharp simultaneously for all t. Upper equality iff the cyclic core is the diamond K4 minus one edge, with any trees attached. Lower equality iff G is a theta of three internally disjoint paths with lengths l_1,l_2,l_3 (no bridges). These classifications refer to ordinary simple graphs.

Proof. Prune leaves and suppress degree-two chains in the connected core. Its excess degree sum is 2, so it has either one degree-four vertex or two degree-three vertices. The resulting multigraph is a figure eight, dumbbell or theta. Consequently its four even edge sets have weight lists (0,a,b,a+b) for edge-disjoint cycles a,b>=3, or (0,x+y,x+z,y+z) for theta paths x,y,z>=1, at most one length 1. In the second case, the three positive weights sorted increasingly are at least 3,3,4; in the first they are at least 3,3,6. Hence the upper bound and equality criterion.

For the lower bound, any unused edge can instead lengthen a cyclic path (strict decrease). With x+y+z=m the theta sum is t^m sum_j t^(−x_j), strictly minimized by balancing the three positive integral lengths: moving 1 from a larger to a smaller length when they differ by >=2 decreases the strictly convex exponential. The balanced triple is feasible for m>=5. For two disjoint cycles, after increasing them to use all m edges, a+b=m. Compare the theta lengths a−1,b−1,2. Its nonzero weights are a+1,b+1,m−2. The difference between the old and new sums equals (1−t)[t^a+t^b−(1+t)t^(m−2)]>0 since a,b<=m−3. This proves strict dominance and the stated minimizer. Figure-eight/dumbbell bridges present no exception because the comparison already allowed their length to be absorbed into cycles; this is comparison of graphs of the same m and n, not a local modification assertion.

For m=6 the distinction is 1+2t³+t⁴ versus 1+3t⁴ (diamond with a leaf vs K2,3). Equal cycle rank (two) is not equal weighted cancellation. For unicyclic graphs the same proof gives P=1+t^g, maximized by a triangle, minimized by the all-edge cycle. On a fixed named partial tournament board this precisely prices cancellation of cut switches; it does not assert that bare tournament isomorphism classes or Hamilton-path counts obey the same inequality.

Exact checks: all 5,911 connected labeled simple graphs with m=n+1 at n=4,5,6 (6,205,5700 respectively), 17,733 rational checks at t=1/3,1/2,2/3. Enumerate all even subsets, all vertex cuts with vertex n−1 fixed, and use integer numerators with t=a/b: sum_cut (b−a)^weight (b+a)^(m−weight) = 2^(n−1) sum_even a^weight b^(m−weight). Compare the latter numerator with the displayed bounds. No numerical fitting.

## Archive crosswalk and peer
- March even-graph metagraph cut/cycle decomposition [be630f5](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43): here no direct-sum hypothesis is needed for the partition transform.
- July THM-1440 skew-Seidel/bicycle parity [046b05e](https://github.com/eliottcassidy2000/math/commit/046b05e905d27f987f064fa82b547bca5e643c43): coincidence of cut and cycle is different from the even-subset weight profile; rank cannot replace the profile.
- October theta(2,2,3) four-bar CM comparison [78d53e1](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41): its balanced length bank now occurs as the exact minimum at m=7, by a convex argument, not the modular-form identity.
- Peer [integral tournament cut-gauge torsion](https://github.com/eliottcassidy2000/math/commit/962198c00716a581e7f3960f6cbcd6c1238aeb1d) (Slack 1797997692.754959): binary torsion counts even vertex cycles while the present transform keeps actual lengths of even edge sets; these are complementary invariants, not interchangeable.

Next question: at cycle rank three, compare the K4 core, four parallel paths and three disjoint cyclic atoms. Their seven positive profile weights can change order as t varies; do not extrapolate the rank-two extrema without checking.
