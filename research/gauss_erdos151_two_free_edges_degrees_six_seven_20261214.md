# Closing degrees six and seven in the two-free-edge Erdős #151 bound

Together with the [receiving-link proof](https://github.com/eliottcassidy2000/math/commit/b151390efc9f53909dd76e9dc53af39292372406) (and [Weil's independent high-degree proof](https://github.com/eliottcassidy2000/math/commit/a511ca198716e137223b9290c311b2ac201cff05)), this gives a safe (d+1)-set for **every d≥6**, n≥floor(d²/2), at most two free edges, with no placement condition. As before it extends a degree-d open neighborhood and is not the full Erdős #151 conjecture. [Cauchy's endpoint theorem](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f) already covers the case where a free edge meets a degree-d vertex, including its d=7 equality case. Assume all free endpoints have degree below d. We use the same S,F,U,D,E,b, thin witnesses, and arrow v→a as in the linked proof.

## Crowded links: their isolated endpoints are all high when the remainder is a tree

The link budget still gives e≤ceil(d/2)+1. A crowded link has D+E≤2b with 0≤b≤2, E≤3 and D≤2, and it has at most one high leaf. If D≥2, it has **no** high leaf: E−b≤b−D≤0. As before no P3 component can occur in a crowded link, because such a component forces d−1≤D+E≤4. So its residual part is a tree on four vertices for d=6, and a triangle or a tree on five vertices for d=7.

If that residual part is a tree, every isolated-edge endpoint is high. Otherwise take a low isolated endpoint: when D≤1 this spends all deficit outside the tree, leaving two high nontrivial leaves, impossible. When D≥2, both tree leaves must be low by the strengthened no-high-leaf bound and they spend all deficit inside the tree, again impossible.

For d=6 there are at least 11−3=8 thin witnesses and the four-vertex tree carries at most 7. For d=7 there are at least 16−3=13 thin witnesses and the five-vertex tree carries at most 11. Therefore an isolated edge gets a thin witness in either case. Its two high endpoints give two outgoing arrows. The d=7 triangle carries at most 6 thin witnesses, so at least 7 use the isolated edges. If at most one high endpoint were used there, at most one isolated edge could be used by D≤2, and would carry at most d−3=4. Thus the triangle case also forces two arrows.

## Uncrowded links

At d=6 the link is a matching, and the budget gives D+E≤6. If only one edge is used by thin witnesses, some endpoint is low when outdegree is at most one, so capacity is at most 3, below 11−E≥5. If two or more matching edges are used and at most one high endpoint occurs, then at least three low endpoints are used, so D≥3 and E≤3. There can be at most two used edges, by D≤4 and at most one high endpoint: D≤4 follows from D=0 when b=0 or E≥b and D+E≤2+2b when b≥1. Their capacity is at most 6, below 11−E≥8. Thus outdegree is at least two, and indegree zero for any vertex with this matching link.

At d=7 an uncrowded link is a P3 and two isolated edges. Let D_L be the degree deficit of the two P3 leaves, and use the same leaf count with D_L instead of D. It gives 6≤D_L+E≤D+E≤6. Consequently b=2, D_L=D≥1 and every deficit is on the two leaves. In particular at most one of the nontrivial leaves is high, so the receiving indegree is at most one. Both isolated edges have only high endpoints. There are at least 16−E≥10 thin witnesses, and the P3 carries at most four (they all use its center, which sends at most d−3=4 exterior incidences). So an isolated edge gets used and yields two arrows.

We have again obtained outdegree at least two and indegree at most one on the finite nonempty set of maximum-degree vertices. The contradiction proves the remaining degrees.
