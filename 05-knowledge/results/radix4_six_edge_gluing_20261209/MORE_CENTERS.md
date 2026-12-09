# Two more centers with the same one-gate seam

In PHYSICAL_WINDOWS.md, the coefficient of 2^L is the number of two-run skeletons in a pinned block with one exterior inlet. The inlet condition does not depend on there being only five exterior vertices. Using six, there are at least two genuinely different extra center tracks, with all four odd residues at each height. The second is a binary-power center; the first is not a repadding of the old coefficient-6 track.

Use exterior labels 0,…,5 with 0 the unique inlet (0→B; B→every other exterior). Among exterior labels begin forward and reverse positions from a bit mask in lexicographic pair order, zero based. The two sets of four readers are:

| exterior masks (in digit order) | common two-run coefficient a | offsets b |
|---|---:|---|
| 75,139,18,357 |18| −7,−5,−3,−1 |
| 312,337,144,1315 |32| 1,3,5,7 |

Let E be the exterior tournament and U=E−0. For each mask the exact two-run count is
\[
 a=\sum_{\emptyset\ne S\subseteq U} \#\mathrm{Ham}(E[S\cup\{0\}],\mathrm{end}\ 0)\cdot H(E[U\setminus S]).
\]
The empty path has multiplicity one. This comes from the forced order B, P, 0, B, Q; the first run must start the full path because the unique possible inlet is spent on the return. With one run, either start in the block and follow a Hamilton path of E not starting at 0, or enter after a path ending at 0 and leave a remaining path on U. The latter adds H(U) for the empty prefix preceding 0. Thus the one-run count is
\[
 H(E)-\#\mathrm{Ham}(E,\mathrm{start}\ 0)+a+H(U).
\]
Consequently \(b=H(E)-\#\mathrm{Ham}(E,\mathrm{start}\ 0)+H(U)-a\) and \(H(L)=a2^L+b\). The table is verified by this small subset calculation with explicit masks; growth in L does not enter verification.

At L=2+2k the additional centers are 72·4^k and 128·4^k. These are actual additional physical reader banks with the same prescribed inlet and four distinct offsets at arbitrary heights, not independent shifts applied to a completed tournament. Together with the old center they prove a larger collection of exact recursive windows and still only O(log X) window centers up to X. A universal argument would need a family of exterior seams whose admissible coefficients can be selected from the target; simply making L larger cannot solve that problem.
