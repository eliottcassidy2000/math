# Exact squared Gram flux for regular tournament diamond divergence

Ordered session 153/223; pinned crypto-notes manifest directory 000112 (manifest only). Independent graph harmonic analysis; this closes a parity pattern seen in sessions 098–100 and connects the SCC centroid to the earlier signed Gram moment work.

Let T be regular of size 2r+1, and k_uv=# common outneighbors of distinct u,v. Equal scores give the same count of common inneighbors. Set D_v=A_v-3B_v as in 098 (top-cycle diamond divergence). **Theorem:**
D_v = sum_{u→v} k_uv² - sum_{v→u} k_uv².
In particular D_v is always even, and the fourth SCC centroid defect is exactly 1/12 of this oriented pair-Gram flux. The orientation of the pairs is indispensable; the Gram spectrum alone does not fix the flux.

## Proof
Write I=I_v, O=O_v. For a vertex u∈I, its outdegree within I equals r-1-k_uv, because it beats v and shares k_uv wins with v in O. Likewise for u∈O its inner outdegree in O is k_uv. Define f(k)=C(r-1-k,2). Then
B_v=C(r,3)-sum_{u∈I}f(k_uv)
by the transitive-triple count in I.

For each w∈O, count cyclic triangles through v inside I_w by summing internal scores of v's outneighbors there, minus choose(internal score of v,2). Those outneighbors are precisely u∈O with u→w; u's internal score there is r-1-k_uw. Each arc in O is counted once, giving
A_v=(r-1)C(r,2)-sum_{unordered u,w∈O} k_uw -sum_{w∈O} f(k_vw).

The unordered-pair sum is computed by common targets x: it equals Σ_x C(#O vertices beating x,2). At x=v this count is zero; for x∈O it is r-1-k_vx; for x∈I it is r-k_vx (use the regular score of x and x→v). Thus that sum equals
sum_{x∈O}f(k_vx)+sum_{x∈I}[f(k_vx)+(r-1-k_vx)]
=sum_{all x≠v} f(k_vx)+C(r,2),
because the last internal-score sum is C(r,2). Substituting A-3B, the constants cancel:
D_v=2sum_I f(k_uv)-2sum_O f(k_uv).
Finally Σ_I k_uv=Σ_O k_uv=C(r,2), being the internal indegree sum of I and outdegree sum of O. Since both shores have r vertices, all constant and linear terms in 2f(k) cancel, leaving the squared flux formula.

## Consequences
D_v even follows either from the intermediate formula or k²≡k mod2. This proves the parity observed throughout the finite regular censuses. For a DRT, k_uv constant, so D=0 directly. For regular n=4t+1 use the same formula with centered k_uv around any constant since linear terms cancel. In skew notation S S^T has offdiagonal given directly by among n-2 common remaining positions, the agreeing signs are 2k_uv and disagreeing n-2-2k_uv, giving G_uv=4k_uv-(n-2). Hence D_v=(1/16)[Σ_I G_uv²-Σ_O G_uv²]. This is the precise Gram bridge.

Three roots: earlier maximum-diamond signed Gram variance, tournament score vs circulation split, and 3+1 tetrahedron centroid harmonic divergence. The odd-to-even parity shadow here is controlled by a fully named quadratic pair register, not by A000568 counts alone.
