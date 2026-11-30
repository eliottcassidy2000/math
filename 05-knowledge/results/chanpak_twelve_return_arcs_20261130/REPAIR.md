# A physical correction of 737 half-paths and its direction

The [width-two near miss](../chanpak_ten_boundary_flip_20261130/JOINT.md) has a fixed tournament with 32,641 Hamiltonian paths. Reversing its marked arc gives 31,165, and the required count is 32,639. The missing half-increment is the [level-11 norm](../artin_zeckendorf_aliquot_level11_20261130/COLOURS.md) \(737=10^2+10\cdot13+3\cdot13^2\). The result below identifies precisely which side of an arc flip can receive a positive correction by inserting vertices while keeping its partner fixed.

## The decreasing side of a flip is rigid under neutral insertion

**PROVED.** Let \(T\) be a finite tournament, \(T^e\) the result of reversing one old arc, and \(D\) any larger tournament containing \(T\) as an induced subtournament. Write \(H\) for the ordinary directed Hamiltonian path count. If
\[
H(D)=H(T),\qquad H(T^e)<H(T),
\]
then \(H(D^e)=H(T^e)\). There is no bound on the number of new vertices, and all their contacts with old vertices may be chosen independently.

The positive odd-cycle packing expansion counts each collection of pairwise vertex-disjoint odd directed cycles of length at least three with weight two per cycle, including the empty collection. Every packing in \(T\) persists in \(D\). Equality therefore forbids every directed triangle using any new vertex. Order the strongly connected components of \(T\) forward. Each added vertex is uniform on each component, since mixed contacts on a strong component give a triangle across the partition of the component. It cuts this order into an initial segment beating it and a final segment that it beats, since an inversion gives a triangle. The new vertices in each gap form a transitive tournament. Vertices in different gaps must be ordered forward by the triangle test with an intervening old vertex. Thus \(D\) inserts only singleton components into the old component order. Conversely, every such extension is neutral because Hamiltonian paths concatenate independently across its components. [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) · [prior orbit-separation argument](../chanpak_63_group_actions_20261129/GROUPS.md)

Reversing a forward arc between components retains every old packing, since no old cycle used that arc. A decreasing flip must therefore lie within one old component. After reversing it, the padded singleton blocks remain outside that component, so concatenation proves the result. In particular, the 31,165 side is fixed by **every** common induced extension that preserves 32,641. The argument applies separately at any module width and also when vertices are added simultaneously at both ends of a Hamiltonian path.

## Where a neutral vertex can deliver the full norm

**PROVED.** Let two tournaments \(A,B\) have rooted vertices \(a,b\). Place them in an ordered join \(A\to B\), optionally inserting a transitive chain of \(t\) vertices at the cut. Flip the old arc \(a\to b\). On the left define \(L_i\) by summing \(H(A-P)\) over nonempty directed paths \(P\) starting at \(a\) with number of vertices congruent to \(i\bmod2\). Define \(R_i\) similarly for paths in \(B\) ending at \(b\), with \(H(\varnothing)=1\). Write
\[
C_{\rm even}=L_0R_0+L_1R_1,\qquad C_{\rm odd}=L_0R_1+L_1R_0.
\]
At \(t=0\) the count after the flip is \(H(A)H(B)+2C_{\rm odd}\); at every \(t\ge1\) it is \(H(A)H(B)+2^t(C_{\rm even}+C_{\rm odd})\). The common unflipped count is \(H(A)H(B)\) throughout. Hence inserting a single vertex changes the flipped count by exactly \(2C_{\rm even}\).

Every odd cycle crossing the cut uses \(b\to a\), so a packing contains at most one. Its other vertices specify a rooted path from each flank and an increasing subset of the inserted chain. With no chain, combined path length must be odd. With a nonempty chain, half the subsets give the needed parity. The remaining cycles are packed independently on the two complements. This is the singleton-chain specialization of the [two-block seam law](../chanpak_whip_seam_20261115/BACK_CROSS.md) and the [intervening-block factorization](../moore_mazur_contacts_20261129/PETERSEN.md). If \(B\) is the rooted converse of \(A\), the one-vertex half-increment is \(L_0^2+L_1^2\). Such a symmetric cut excludes 737, since a prime \(3\bmod4\) dividing a sum of two squares divides both coordinates, but \(11\mid737\) and \(11^2\nmid737\).

**FINITE-EXACT witness.** Encode a tournament by the bits for \(i<j\) in lexicographic order, with 1 for \(i\to j\) and vertices numbered from zero. On the left use `1101111101` at root 0. On the right take the **converse** of `110011110111111` at root 2. The flank heights are \(9,37\) and the two rooted vectors are \((10,11),(33,37)\). Then
\[
 C_{\rm even}=10\cdot33+11\cdot37=737,\qquad C_{\rm odd}=733.
\]
The same physical arc has counts \(333\leftrightarrow1799\) before insertion and \(333\leftrightarrow3273\) after insertion. The full 1,474 ordinary-path correction is realized on the higher side. The root data give a bilinear formula for the integer represented by the Hecke norm. An actual one-arc gain of 1,474 also occurs without an induced insertion. Take left word `1101111110` with root 1 and the converse of right word `101001111111111` with root 1. The vectors are \( (12,13),(29,30) \), giving \(C_{\rm odd}=12\cdot30+13\cdot29=737\). The cut flip then reads \(171\leftrightarrow1645\). A map intertwining the Hecke operator with a tournament operation remains open.

## Which norm coordinates can be read literally at a root?

**PROVED using a finite census.** Over rooted tournaments of every order, the only ordered start-parity vectors with coordinate sum 23 are
\[
 (0,23),\quad (8,15),\quad(9,14),\quad(11,12).
\]
In particular the coordinates \((10,13)\) in the norm representation cannot themselves be the two parity masses of any single flank. This explains why a physical representation of 737 needs a change of coordinates or a different factorization.

Let the root belong to component \(C\), with predecessor tournament \(U\) and successor tournament \(V\). Each rooted path stays out of \(U\). Its part in \(V\) is any directed path there, including empty. Therefore the sum of its parity masses factors as
\[
 H(U)(L_0(C)+L_1(C))\sum_{S\subseteq V} H(S)H(V-S).
\]
For nonempty \(V\), complementary subsets pair off, giving an even last factor. Thus \(V\) is empty. Now \(H(U)\) divides the prime 23. If it is 23, the root has total mass one in \(C\), hence its vector in the full tournament is \((0,23)\). This is realized by placing any height-23 tournament before a singleton. For instance the six-vertex word `110001111111111` has height 23. If \(H(U)=1\), the vector equals the one in \(C\). Cutting a Hamilton path just before its root injects it into a rooted-path and complement cover, so \(H(C)\le23\). The [Busch lower bound, THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md) gives \(H(C)\ge25\) in orders at least seven. Exact enumeration of all strongly connected rooted tournaments through order six gives \((11,12)\) at order five, and precisely \((8,15),(9,14),(11,12)\) at order six. There are no earlier hits.

## Allowing old arcs to change

**FINITE-EXACT.** In the specific [11-vertex marked seed](../chanpak_ten_boundary_flip_20261130/JOINT.md#the-census-and-the-unique-near-miss-up-to-converse), keep vertex 8 as the width-two transitive module and preserve the orientation of the physical upper arc \(\{3,4\}\). Choose any two of the ten exterior vertices. Arbitrarily replace all their incidences, including the arc between them, subject to those conditions. For each new upper, reverse \(\{3,4\}\) to get its partner. This includes all modifications supported at a single exterior vertex. There are 19,136,512 labelled presentations, with multiplicity across choices of the two vertices. Exactly 330 retain the upper count 32,641. None gives 32,639 on the flipped side, even when both width-one requirements are dropped. The nearest lower count is **32,723**, only 84 high. It occurs on mutable vertices 2 and 5 with masks 18,67. Each mask records which earlier vertices the reinserted vertex beats, reading the fixed vertices in increasing order and then appending vertex 2 before vertex 5.

For comparison, a single new vertex with mixed contacts respecting the width-two module increases the original upper count by at least 27,808. Its minimum lower increase is 26,776. Both minima occur at mask 2 on the eleven contracted vertices. These figures refer to adjoining a vertex; the two-star search permits old arcs to change.

The [exact replay](REPAIR.cpp) uses the repo's endpoint subset DP to calculate all insertion heights on the retained vertices. It also checks the physical 737 correction directly on the 11- and 12-vertex joins. Run in this directory with the nauty include and library paths for your installation.

```sh
c++ -O3 -std=c++17 REPAIR.cpp -I/opt/homebrew/include -L/opt/homebrew/lib -lnauty -o /tmp/chanpak-737-repair
/tmp/chanpak-737-repair
for n in 1 2 3 4 5 6; do gentourng -cq "$n" | /tmp/chanpak-737-repair --parity23 "$n"; done
```
