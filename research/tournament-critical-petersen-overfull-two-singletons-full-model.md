# The 2q switching threshold is exact in the full model with two singletons

Extend [Euler's sparse-shore construction](./tournament-critical-petersen-overfull-face-sparse-shores.md), which fixes the two big-to-small arc families. For a projective face with occupancies (a,1,1), a≥q and even q≥2, **all** new-new arcs may vary, and the exact excess over the one-apex baseline is still

    2q(a−q) + min(a,2q).

In particular q=2, a=5 has true unrestricted optimum 16, not just an upper bound from one submodel.

## Same-large-shore flips are strictly wasteful

Write A for the large shore and B,C for the singleton clones. Reset every flipped AA bit to canonical. Each flipped pair loses its 3q active triangles with an old third point, at least 2q of which were retained by the pair cap. These lost reports belong to disjoint pools. Any all-new triangle with three A points becomes inactive. For each reset pair, only two all-new triangles (third point B or C) can become newly active; keep these rather than omit them. This creates no cap burden and changes no one-apex report. Since 2q>2, no optimum flips an AA bit.

## Separate pools along each singleton

Fix the B lane, and write x₀ for the number of A–B bits that are canonical, x₁=a−x₀ for the flipped ones. The C lane has analogous counts y₀,y₁. Let d be the indicator that BC is flipped. Use the three disjoint old completing sets P_AB,P_AC,P_BC of size q.

For each old v in P_AB, the pair vB has x₀+d active reports from canonical AB and flipped BC. Hence at least q·max(0,x₀+d−q) of those reports must survive. Separately, each flipped AB pair sees 2q old-third reports outside P_AB and x₀ active all-new AAB reports (one A of each AB sign). The latter are charged to their **unique** flipped AB edge. These pools for distinct flipped pairs do not overlap. By its pair quota each such AB pair forces q+x₀ reports from this pool. Thus the B pools contribute at least

    q(a+d−q) + x₀x₁ + q·max(0,q−d−x₀).

Use the same expression for C. The two lanes are disjoint: the BC reports counted for B use P_AB and those counted for C use P_AC; the repeated-site reports are AAB versus AAC; the other reports name different singleton labels. No transversal ABC report has yet been counted.

If d=1, the two expressions already sum to at least 2q(a−q)+2q. If d=0, let m be the number of A points where their AB and AC bits have different flip indicators. For BC the q old-third reports in P_BC plus the a−m active ABC reports must pay at least a−m retained reports. This pool is disjoint from both lanes. If both lanes are mixed, x₀x₁+y₀y₁≥2(a−1)≥m. If precisely one lane is mixed, its product is at least a−1≥m. If neither is mixed and m=0, we already pay a. In the only remaining case the lanes are opposite constant profiles, thereby one lane has x₀=0 and incurs the extra q²≥2q. In all cases the total excess is ≥2q(a−q)+min(a,2q).

Euler's construction for b=c=1 attains equality: take both large-small arc families canonical and choose whether to flip BC. Thus allowing heterogeneous large-small bits, or even same-shore bits, cannot defeat the threshold in this full two-singleton model.
