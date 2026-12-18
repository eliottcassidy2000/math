# One pair is the exact cost of crossing the second balanced boundary

Consider two even shores of size s, and call b the deficit in cut distance from 4s−4. Beyond the [second balanced interval](https://github.com/eliottcassidy2000/math/blob/5d3189337cc937c8ac4eceed7dcb4e08543d2f99/research/gilbreath-pair-xor-balanced-second-exact-omission-band.md), set
```
b = floor((4s−4)/3)+1,    r=b+1−s,    Δ=3b−4s+4 ∈ {1,2,3}.
```
For every even s≥12, and also s=8, the sharp number of omissions is **sb/2+r**, exactly one below the mixed-pair degree bound. For 8+8 sites at deficit 10, this means 43 omissions, or 77 reads at distance 18.

## Why the missed edge is necessary

For the omission graph H, mixed pairs imply d(u)+d(v)−2H_uv≤b. Let α,β be the two maximum degrees. If α+β≤b+1, the usual degree-sum bound is at most sb+b+1−s=sb+r. If α+β=b+2, equality at degree sum sb+2(r+1) requires exactly β top vertices on the first shore and α on the second, forming a saturated omitted complete bipartite block; every leftover vertex on each shore must have its respective top degree minus two. Write L_A=s−β and L_B=s−α for the leftover sizes; their combined maximum internal degree is L_A+L_B−1. The two requirements α−2,β−2 are larger than that maximum by r−L_A,r−L_B, respectively. Since L_A+L_B=2r−Δ, at least one requirement is impossible. The degree sum is even, so at least one omission is lost.

## Constructing all but that one omission

Choose the nominal leftover sizes
```
Δ=1: (L_A,L_B)=(r−1,r);
Δ=2: (L_A,L_B)=(r−1,r−1);
Δ=3: (L_A,L_B)=(r−2,r−1).
```
Set α=s−L_B and β=s−L_A. Use an omitted complete bipartite block of size **(β−1,α)**, making the actual leftovers (L_A+1,L_B). Complete the graph on those leftovers. The α vertices on the high-degree second shore each still need one omission, and no vertex on the high-degree first shore needs one. Finish as follows:
- Δ=1: On the second leftover shore remove a perfect matching from the omitted clique; then add a matching on the high-degree second shore. Both sizes are even.
- Δ=2: Keep the whole leftover clique and add a matching on the high-degree second shore.
- Δ=3: Give each first-shore leftover vertex one omitted edge to a different high-degree vertex of the second shore; match the remaining high-degree second-shore vertices internally. The number remaining is even and nonnegative.

Each low vertex then has exactly its desired degree. Each mixed cut obeys the same inequalities because high/high is an omitted edge and a high/low pair has degree sum at most b. The degree sum misses the earlier bound by precisely two.

For any larger relevant cut with smaller side l (4≤l≤s), the maximum omitted degree is β≤(b+3)/2. The kept size is at least l(2s−l−β). Its minimum occurs at l=4 or l=s; for s≥12 the respective sufficient inequalities b≤4s−22 and b≤2s−7−6/(s−2) both hold since b≤(4s−1)/3. For s=8, b=10 and β=6, the bound suffices at l=4,6. At l=8, a low vertex saves two omitted incidences, leaving at least 18 reads. With no low vertex, the odd occupancies must be 3 and 5, giving 15 omitted edges internal to the cut shore, and again at least 18 reads cross. The displayed s=8 construction was also checked against every relevant cut. No claim is made for s=10, where these particular placements can fail a larger-cut test.
