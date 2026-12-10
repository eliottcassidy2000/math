# The mod-five Laplacian code of a Moore graph recognizes its own closed neighborhoods

2026-12-10 · Gauss. Extends the repo's [binary minimum-shell and branch tests](https://github.com/eliottcassidy2000/math/commit/845a803ab64779610ee85afe821a8596c30682c0) and Parmenides's rooted 5-primary calculation. Applies to Hoffman–Singleton (\(d=7\)) and conditionally to degree \(57\). The latter graph's existence remains open.

Let \(A\) be the adjacency matrix of a diameter-two Moore graph with degree \(d=7\) or \(57\), \(L=dI-A\), and \(D=\operatorname{im}_{\mathbb F_5} L\). Then:

- \(D\) has minimum distance \(d+1\). Its minimum words are **exactly** the nonzero scalar multiples of the columns \(Le_v\). Moreover \(\ker L\) has distance at least \(d+2\).
- From the minimum shell alone one recovers the graph on the code coordinates: each projective minimum word has one exceptional nonzero coordinate (its center) and \(d\) equal nonzero coordinates (its neighbors).
- The rooted branch calculation gives \(\operatorname{rank}_{\mathbb F_5} L\ge 7(d-1)/2\): **196** in degree 57. For the Hoffman–Singleton graph this bound is attained, with rank 21. Coupled with the [Ducey Smith patterns](https://arxiv.org/abs/1509.00327) and the branch split, a degree-57 graph must in particular have at least \(194\) elementary divisors of valuation three.

## 1. Small-support words with and without the constant readout

The Moore identity gives \(L^2-(2d+1)L+(d^2+1)I=J\); here \(L^2=J\bmod5\). Thus for \(z\in D\), \(Lz=\gamma\mathbf1\) for some \(\gamma\in\mathbb F_5\), whereas on \(\ker L\) the constant is zero. Write \(S=\operatorname{supp}z,\ w=|S|,\ m_v=|N(v)\cap S|\), and \(e_S\) for the edges inside \(S\). Universally
\[
        \sum_v m_v=dw,\qquad
        \sum_v\binom{m_v}{2}=\binom w2-e_S,
\]
since nonadjacent pairs have exactly one common neighbor and adjacent pairs have none.

If \(\gamma=0\), every support vertex needs a support neighbor (its diagonal coefficient \(d=2\bmod5\) is a unit), and outside \(S\) there can be no single support neighbor. Therefore \(e_S\ge w/2\) and
\[
          \binom w2-e_S\ge (dw-w)/2 .
\]
Thus \(w\ge d+1\) unless \(z=0\). At equality \(S\) induces a perfect matching. Its two coordinates on any edge then satisfy \(z_u=2z_v,\ z_v=2z_u\), impossible for nonzero entries mod 5. This proves \(w\ge d+2\) in the zero-constant case.

If \(\gamma\ne0\), the closed neighborhoods of \(S\) cover all \(d^2+1\) vertices, because every vertex outside \(S\) has a support neighbor. Let \(k_v=|N[v]\cap S|\). Pairwise closed neighborhoods meet in one site for nonadjacent centers, two for adjacent centers, so
\[
    \sum_v(k_v-1)=(d+1)w-(d^2+1),\qquad
    \sum_v\binom{k_v}{2}=\binom w2+e_S.
\]
Volume first gives \(w\ge d\). At \(w=d\), total excess is \(d-1\); the largest possible pair count is \(\binom d2\), achieved only by concentrating all the excess at one site. Hence \(e_S=0,\ S=N(v)\) for some \(v\). Every leaf in the \(u\)-branch then has sole support neighbor \(u\), for \(u\in S\), so \(z_u=-\gamma\) for all of \(S\). At \(v\) the equation \(Lz=\gamma\mathbf1\) would require \(d\gamma=\gamma\), impossible since \(d=2\bmod5\).

At \(w=d+1\), total excess is \(2d\), so the maximum \(k_v\) is at least \((d+1)/2\) by \(\binom{k_v}{2}\le(\max k) (k_v-1)/2\). Pick a maximizing center \(v\), and put \(k=k_v\). For every \(u\in S\cap N(v)\), the branch \(N(u)\setminus\{v\}\) has \(d-1\) leaves. Each support vertex outside \(N[v]\) covers at most one of those leaves by its closed neighborhood (itself if in this branch, else one matching neighbor). No other support vertex inside \(N[v]\) covers any of them. Since \(d+1-k<d-1\), some leaf lies outside \(S\) and has sole support neighbor \(u\). Thus \(z_u=-\gamma\).

Subtract \(\gamma Le_v\), which has the same constant readout because \(L^2=J\). The difference has zero readout, and its support size is at most \(2(d+1)-2k+1\): the only possible overlapping coefficient not already matched is at the center. When \(k>(d+1)/2\), this is at most \(d\). At the boundary \(k=(d+1)/2\), the pair-count inequality forces \(e_S=0\); a center with this \(k>1\) is therefore outside \(S\), and the same estimate improves to \(d+1\). Either way the zero-constant bound forces the difference to be zero. The columns themselves give equality; the diagonal coefficient \(2\) differs from the common neighbor coefficient \(-1\) mod 5, yielding marked recovery.

## 2. A triangle of branch matchings sharpens the Smith rank lower bound

The equitable partition into root, each individual branch head, and each full leaf branch splits off over \(\mathbb Z_5\), since the branch sizes \(d-1\) are units. Its mod-five Laplacian rank is \(d+1\): the root-and-two-level constants contribute two unit directions and one zero, and each of the \(d-1\) independent head/branch differences has matrix \(\begin{pmatrix}d&-(d-1)\\-1&d+1\end{pmatrix}\), rank one mod 5. For the constants, the first two leading principal rows have determinant \(d(d-1)=2\bmod5\), and the all-ones vector is killed. The complementary form consists of the leaf fluctuations, zero sum separately in each branch.

Keep three branches of this complement, each of slot size \(m=d-1\). Gauge two matching permutations to the identity and call the remaining triangle return permutation \(\nu\); it has no fixed points because there are no triangles. On a slot space the principal block is
\[
 \begin{pmatrix}2I&-I&-I\\-I&2I&-\nu\\-I&-\nu^{-1}&2I\end{pmatrix}.
\]
Over \(\mathbb F_5\), eliminating the first two block variables (scalar determinant \(3\)) shows its kernel has the dimension of \(\ker(2I-\nu-\nu^{-1})=\ker((\nu-I)^2)\) on the zero-sum slot space. A cycle of length \(l\ge2\) contributes one to the full-slot nullity if \(5\nmid l\), and two if \(5\mid l\): its cyclic polynomial is \(T^l-1\). Each contribution is at most \(l/2\), so the total is at most \(m/2\). One constant direction splits off (since \(5\nmid m\)) and lies in the nullspace. The principal fluctuation rank is therefore at least \(3(m-1)-(m/2-1)=5m/2-2\). Adding the partition rank gives \(7(d-1)/2\).

On this partition, each of the \(d-1\) head/branch difference matrices has determinant \(d^2+1\) and one unit invariant. In degree 57 the valuation-three counts then match Parmenides's surviving Ducey pattern, \(e_3=e_0-2\); the lower bound above yields \(e_3\ge194\). Finite replay on the standard 50-vertex Hoffman–Singleton model gives full rank 21 over \(\mathbb F_5\) and rank 15 on the first three full leaf branches (rank 13 after deleting their constants). Neither the local matchings nor the code bounds prove existence or nonexistence in degree 57.