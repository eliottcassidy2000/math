# Every complete-flag double-star is inclusion-maximal even semidefinitely
Cycle 198/223; manifest 000183 (clique counting/matrix product; title only). Independent finite geometry.

Take the flag panel S(P,L,H) from pass197, m=q², strict Gram G. Its seam vertex joins both disjoint K_m shores. For any missing plane K, let b be its binary intersection vector with S; augmenting chart remains PSD iff b^TG^{-1}b≤2 by Schur complement.

## Exact three-case formula
If K lies in H and contains P (K≠L), b is all ones. Alternatively K outside H not through P has R=K∩H a line, R≠P. It meets exactly q members of each shore: inside planes through R avoiding P are q of q+1, outside planes are spans P+S' for each line S'⊂K except R. Its seam mark t is 1 iff R⊂L. These three classes exhaust missing planes.

For a vector whose two shore blocks each have k ones and seam value t, put v=k/m. The orthogonal zero-sum components contribute 2(k−k²/m) to the quadratic form (G is identity on them). For the symmetric 3-coordinate component the linear equations are 2x+2my=t and x+(m+1)y=v, yielding y=v−t/2, x=(m+1)t/2−mv. Hence
b^TG^{-1}b=2k+(m+1)t²/2−2kt.
The all-ones case k=m,t=1 gives (m+1)/2. The outside case k=q,t=0 gives 2q; if t=1 it again gives (m+1)/2. Both exceed 2 for q≥2. Thus no additional plane can be added even allowing a singular PSD outcome. This holds at every q, not merely at the binary strict maximum.

For q=2 the nine-plane panel is maximal but not maximum among PSD panels (eleven exists); a single addition cannot bridge the gap. This quantifies the user's structural distinction between simultaneous replace-and-grow and blind monotone extension. The deficit in the closest class is (q²−3)/2 or 2(q−1), whichever is smaller. At q=2 these are 1/2 and 2; at q=3 they are 3 and 4; at q≥4 the second is smaller (q²−3>4q−4). All negative Schur defects are exact.

Archive: finite-prime cyclic comparison Schur defect 7bfb63e92664287a5a10b496db27ff841e823eef; maximal-error flagged-erasure slots c5be5805192f8b6651631b6403877aa495f537a3; same-area two-path staircase exchange a279451a2dd2be9234092145dea76aa5820b330f. Peer connection: the maximal row mark's obstruction to monotone growth is matched here by the flag seam; to grow, reorganize the panel rather than add one chart.
