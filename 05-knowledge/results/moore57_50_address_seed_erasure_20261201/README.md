# Fifty tournament addresses mark the 49- and 48-branch panels

**2026-12-01.** The [older 50-vertex tournament decoder](../moore_three_tournament_orders_20261130/README.md) produces two objects on the same address set: Hoffman–Singleton \(H\), and a degree-57 equitable quotient candidate \(B=2I+5P+K\) with 65 sites per address. It does not supply all literal contacts. The [49-branch inverse](../moore57_exact_branch_erasure_20261201/README.md) instead takes literal matching tables and gives at most one completion. Here the Hoffman–Singleton seed ties their indexing together exactly, without conflating the two kinds of input. All degree-57 geometry below is conditional on a completion containing a copy of \(H\); only the address-specific conclusions also require the old \(B\)-quotient and its seed transversal.

## 1. Locate the fifty addresses in the rooted graph

Let \(G\) be degree 57 Moore and contain a Hoffman–Singleton subgraph \(H\) on 50 vertices, for the target application the one-vertex-per-address seed of the older construction. Any degree-seven copy is induced (a new internal edge would close a triangle through the unique common neighbor in \(H\)). A vertex outside \(H\) has at most one neighbor in \(H\): a pair of seed vertices either are adjacent or already have their unique common neighbor in \(H\). Let \(P\) be the set of vertices with one seed neighbor and \(Z\) those with none. Then
\[
 |H|=50,\qquad |P|=50(57-7)=2500,\qquad |Z|=3250-50-2500=700.
\]
Root the Moore chart at \(r\), and call the head together with its own leaves one branch.

* If \(r\in H\), the seed is the root and seven branches, each with one seed head and six seed leaves.
* If \(r\in P\), one branch contains the seed head \(h\) and its seven seed neighbors. Each of the other 42 seed vertices occupies a distinct branch as a leaf: all the other heads are outside \(H\), hence touch at most one seed vertex. There are 43 occupied branches.
* If \(r\in Z\), the 50 seed vertices are all leaves, in **50 distinct branches**. For each \(h\in H\), the unique midpoint of \(r,h\) is the head marking that branch; two seed vertices cannot use one head. Consequently 700 choices of root admit the fifty-address marking, and seven of the 57 branches have no seed marker.

This last case is the geometric bridge. One does **not** put Hoffman–Singleton on the root and 49 heads: they induce a star. Moreover in the old \(B\)-quotient the \(57\) neighbors of any root use just \(1+3+40=44\) different address colors, from the root's own color, three Petersen neighbors in its packet, and forty external colors. So retaining 49 heads cannot realize 49 distinct old addresses. The leaf markers may name 50 distinct addresses even though their 50 heads need not have distinct colors.

## 2. The tournament arcs are the two-deletion overlaps

Fix one of the remote roots. For each address \(a\), let \(X_a\) be the observed 49-branch panel comprising all seed-marked branches except the one marked by \(a\). The seven unmarked branches are always skipped. For \(a\ne b\), the intersection of their branch sets is the panel \(X_{ab}\) with 48 branches, omitting both \(a,b\). Conversely each \(X_{ab}\) lies in exactly two of these fifty panels, \(X_a,X_b\). This identifies the 1,225 two-deletion panels with the unordered pairs of the 50-vertex tournament. Its actual arrow on \(ab\) orients the transition between the indexed 49-panels across that common 48-panel.

Thus the tournament is a compact **index and direction scheme for the overlaps**. It does not encode the 1,176 literal matchings of one \(X_a\). If you have those matchings for one panel and they extend, the 49-branch theorem reconstructs the full graph, hence every other panel. The 48-panel does not get a free inverse from the arrow between its two extensions: the additional whole branch contacts would still need to be recovered. This distinguishes the quotient decoder, overlap indexing, and exact erasure inverse.

### A marked Gram test at 48

On a retained board \(X\), the Gram graph has adjacency between two distinct retained leaves if they have a common erased leaf. Restrict this readout to the surviving seed markers. Two seed vertices have no common neighbor if adjacent in \(H\); otherwise their only common neighbor in all of \(G\) is their midpoint in \(H\). Among the erased leaves only the omitted seed markers can therefore contribute to the marked Gram graph.

* On \(X_a\) the marked shadow is one \(K_7\) on \(N_H(a)\) and 42 isolated marks.
* On \(X_{ab}\), if \(ab\) is a seed edge, it is two disjoint \(K_6\)'s and 36 isolated marks.
* If \(ab\) is not a seed edge, it is two \(K_7\)'s meeting in their single midpoint, plus 35 isolated marks.

Thus the 50-address decoder predicts **30 Gram edges for 175 panels** and **42 edges for 1,050 panels**, and in fact prescribes their locations. These are conditions on the actual known contact tables \(X\), not just the rolled-up quotient. A pair of retained seed markers in the predicted shadow also anchors a unique **genuine** erased star: no outside vertex touches both marks and no other seed vertex shares this neighbor pair. The relevant groups of six or seven give labels for the two missing seed stars among genuine ones. This does not by itself exclude *fake* full Gram cliques containing those groups. For the 48-branch inverse that distinction remains the bottleneck, alongside recovering the erased branch partition.

## 3. The seed forces a 700-vertex remote graph

The three classes are equitable, with rows and columns \(H,P,Z\):
\[
 Q=\begin{pmatrix}7&50&0\\1&42&14\\0&50&7\end{pmatrix}.
\]
Indeed a remote vertex has a distinct private midpoint to each of the 50 seed vertices. The seven remaining neighbors are remote. A private vertex anchored at \(h\) reaches the seven \(H\)-neighbors of \(h\) through \(h\) itself; each of the other 42 seed vertices has a unique distinct private midpoint. Conversely every private neighbor of the original vertex contributes such a midpoint for some nonadjacent seed vertex, since any other case makes a triangle or gives a second midpoint. This accounts for 42 private neighbors, leaving 14 remote. In the old quotient chart the seed is a transversal, so summing the symmetric \(B-H\) table also gives 50 private and 14 remote sites **in each address**. The local degrees above do not require the quotient chart.

**Each connected component of the induced remote graph has order divisible by 50.** If one has order \(t\), the vector \(1_{\rm component}-(t/700)1_Z\), extended by zero off \(Z\), is orthogonal to constants and has Rayleigh quotient 7 unless it vanishes. The entire Moore graph has maximal nontrivial eigenvalue 7, so the vector is an actual 7-eigenvector. At a private vertex this implies that exactly \(14t/700=t/50\) of its remote neighbors lie in the component. The case where the vector vanishes, namely the whole remote graph is one component, has the same conclusion directly. Thus there are at most 14 components. Any component of the smallest possible size 50 is itself Hoffman–Singleton, by the girth-five Moore bound and uniqueness. In this case each private vertex has one neighbor in each of the two disjoint seed copies and all 2,500 private vertices are indexed by the pairs of seed vertices via unique common neighbors. No size-50 component is asserted to exist.

With the old 50-address quotient and a seed transversal, there is an extra divisibility test. For a remote component of size \(50q\), let \(f\) count its vertices in each address. The local neighbor formula reads \(A1_{\rm component}=7\,1_{\rm component}+q1_P\). Summing over address fibers gives \(Bf=7f+50q\mathbf1\). In each ten-address packet \(g\), writing \(P_g\) for its Petersen adjacency, this becomes
\[
 5\big((P_g f)_i-f_i\big)=\sum_{a\in g}f_a,\qquad i\in g.
\]
So every remote component meets each packet in a multiple of five sites. This constrains a concrete seeded lift, not the general degree-57 problem without a transversal.

The elementary smaller control is informative: a Petersen packet inside Hoffman–Singleton has 10 seed vertices, 40 private, and **no** remote ones. Accordingly the all-seed-leaves marking is new to this particular enlargement, not a construction that automatically recurses at every Moore degree. See [the original Moore family](https://doi.org/10.1147/rd.45.0497) and the [repo's explicit pentagon–pentagram decoder and partial lift](../moore_three_tournament_orders_20261130/README.md).

Run `node replay.js` to check all 50 single and 1,225 double shadows of the actual Hoffman–Singleton graph, the old quotient and its address support, the count identities, and the small Petersen control. The next seeded 48-branch test is to impose the two marked Gram neighborhoods before enumerating genuine stars and use component counts as a separate constraint. Neither the marked inverse nor a full degree-57 lift is claimed.
