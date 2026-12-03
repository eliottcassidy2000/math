# What one converse sheet records about Moore edge signs

**PROVED.** Fix a labelled simple graph $F$ with at least one edge on $n$ vertices. Draw a labelled tournament uniformly, and put $x_{ij}=1$ if $i$ beats $j$, or $-1$ otherwise, for $i<j$. The two equally likely ensembles condition on the sign $X_F=\prod_{ij\in E(F)}x_{ij}$. The sampled object is a tournament on the full vertex set.

For an observer $Q$, write $R_Q=\mathbb E[X_F\mid Q]$. Its two conditioned probability laws have densities $1+R_Q$ and $1-R_Q$ relative to the unconditioned law of $Q$. An ordinary tournament isomorphism class $Q=[T]$ therefore records the signed average
$$R_F(T)=\frac1{n!}\sum_{\pi\in S_n}X_F(\pi T).$$
Let $L=n!/|\operatorname{Aut}(F)|$. A graph is *orientation-even* when every automorphism reverses the reference orientations of an even number of edges. In that case each of the $L$ labelled copies of $F$ contributes one product of edge signs with coefficient $1/L$ or $-1/L$. Distinct supports are orthogonal under the uniform tournament law. Thus the exact variance retained on ordinary classes is $\mathbb E[R_F^2]=1/L$, also the Pearson chi-squared divergence of either conditioned class law from the unconditioned class law. If an orientation-odd automorphism exists, it pairs opposite contributions and $R_F$ vanishes. [Royle et al., graph equinumerosity](https://doi.org/10.1007/s10801-022-01197-0) · [Signed orbit basis](../session90_even_graphs_odd_descent_20261029/even/DECORATED_EVEN_GRAPH_DUALITY.md)

Since $R_F(T^{\mathrm{op}})=(-1)^{|E(F)|}R_F(T)$, merging converse classes erases the entire conditional mean for odd-sized supports. Both ensembles induce **exactly the same probability law on the merged metagraph**. All self-converse classes already have mean zero. At any other node, one bit selecting its ordinary class recovers the ordinary conditional mean including its sign. Its magnitude was already visible. These statements apply to statistics of the merged node and to any walks sampled from it with a common transition rule.

| Moore graph $G$ | Edges | Ordinary-class variance | Converse-merged variance |
|---|---:|---:|---:|
| Petersen | 15 | $1/30240$ | 0 |
| Hoffman–Singleton | 175 | $252000/50!$ | 0 |
| Hypothetical degree 57 | 92625 | $\lvert\operatorname{Aut}(G)\rvert/3250!$ | 0 |

**Dependencies.** The odd-degree rooted Moore calculation gives positive edge-orientation sign for every vertex stabilizer. The full degree-57 result is conditional on existence and uses the additional involution argument in [the Moore parity note](../moore_even_odd_pentagon_20261202/LAYERS.md). For either known graph, vertex and edge transitivity also suffice. A nontrivial sign kernel containing a point stabilizer would have two vertex orbits. By edge transitivity all edges would either stay within them or join them, contradicting connectedness or the presence of a pentagon, respectively. The Hoffman–Singleton group has order 252000. [Petersen sign calculation](../moore_even_odd_pentagon_20261202/TILES.md) · [Hafner's group calculation](https://doi.org/10.1023/A:1025136524481) · [Brouwer's rank-three description](https://aeb.win.tue.nl/drg/graphs/Hoffman-Singleton.html)

## Why the Petersen complement needs a different bit

Let $G$ be the Petersen graph on the ten two-subsets of five letters. For $g\in\operatorname{Aut}(G)$, the orientation signs satisfy $\epsilon_{\bar G}(g)=\operatorname{sgn}(g)\epsilon_G(g)$, since $G$ and its complement partition the edges of the complete graph. Exchanging two ground letters gives three transpositions on the ten two-subsets. Consequently the 30-edge complement character vanishes already on ordinary classes, despite its even size.

Quotienting by even vertex relabellings instead restores it. The odd automorphism just exhibited implies the alternating group reaches every one of the same 30240 graph copies. Moreover $R_G^{A_{10}}=R_G^{S_{10}}$, since the two relabelling cosets give identical sums. The product identity yields
$$R_{\bar G}^{A_{10}}(T)=X_{K_{10}}(T)\,R_G^{S_{10}}(T).$$
The right side has variance $1/30240$, and both factors change sign under converse. Thus the complement signal survives even when converse merging is kept, if one refines the relabelling quotient by at most one parity bit. Ordinary converse-sheet selection and relabelling parity recover different graph characters.

**FINITE-EXACT witness.** Order the ten two-subsets and the 45 pairs of sites lexicographically, and let set bit $j$ mean that the larger site wins on pair $j$, starting at zero. With tournament mask $T=\mathtt{0x123456789ab}$, the signed Petersen sums on the two converse sheets are $-192$ and $192$ over 30240 copies. Thus $R_G(T)=-2/315$. The checker traverses the signed orbit by adjacent transpositions and verifies every repeated sign as well as the complementary character. Run **python3 -B moore_sheet_check.py** from this directory.
