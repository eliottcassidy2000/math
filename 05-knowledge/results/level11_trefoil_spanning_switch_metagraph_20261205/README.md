# Level 11, the trefoil sign, and a four-node switch metagraph

Continues [the level-11 dessin and the chosen Paley chart](../level11_dessin_golden_torsion_20261005.md), [the path second-moment decoder](../spanning_switch_second_moment_geometry_20261205/README.md), and [the four-sphere reading](../four_sphere_j36_ramification_20261205/README.md). The number 12 here is the number of projective directions, not the bar labeled $1|2$ in the four-sphere paper.

## 1. The precise knot bridge

The trefoil complement group is the three-strand braid group $B_3$; its central quotient is the modular group $\mathrm{PSL}_2(\mathbb Z)$. The standard integral representation sends the two braid generators to $U=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$ and $V=\left(\begin{smallmatrix}1&0\\-1&1\end{smallmatrix}\right)$, with $UVU=VUV$ and $(UV)^3=-I$. See [Morier-Genoud on the Burau specialization](https://sophie-moriergenoud.perso.math.cnrs.fr/Publi/Burau-12.pdf). Reducing mod 11 and projectivizing gives the level-11 action on $\mathbb P^1(\mathbb F_{11})$. Elementary row operations show that the reduced braid matrices generate $\mathrm{SL}_2(\mathbb F_{11})$. In dessin coordinates use
$$S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad T=U,\qquad R=ST.$$
Projectively $S^2=R^3=T^{11}=1$, and projectively $SR=T$. On the twelve directions the cycle types are $2^6,3^4,11\,1$. See the [level-11 comparison and original sources](../level11_dessin_golden_torsion_20261005.md). This is an actual route to $2,3,11$, not a claim that the exotic-sphere knot bars are trefoils, that the curve $X_0(11)$ is the knot, or that arbitrary representatives of the augmented triangle group carry the same signs.

To retain the central sign, replace projective rays by the 24 **square-class rays** $(\mathbb F_{11}^2-\{0\})/(\mathbb F_{11}^{\times})^2$. The two over each direction differ by a nonsquare. Because $-1$ is a nonsquare, $-I$ swaps each pair, invisible projectively. The exact permutation types on the 24 rays are
$$S^{-1}:4^6,\qquad R:6^4,\qquad T:11^2\,1^2,$$
with $S^{-1}R=T$ exactly. The corresponding connected oriented permutation-map surface has genus six: $6+4+4-24=-10$. Quotient by the central sign recovers the level-11 genus-one dessin, and the double cover branches over the ten points above the elliptic values (the six points with index two and the four with index three). This signed permutation model matches the previous distinction between a projective identity and a central sign, but its surface is not the four-sphere matching surface.

## 2. Every projective point is a Paley chart

Choose representatives $v_x=(x,1)$ for finite $x$ and $v_\infty=(-1,0)$. On the 12 directions define
$$a_{xy}=\chi(\det(v_y,v_x))\quad(x\ne y),$$
where $\chi$ is the quadratic character. This is a tournament: $\infty$ is a source and its deletion is $\mathrm{Paley}(11)$. Scaling representatives changes it only by a cut. If $Mv_x=c_xv_{Mx}$ then
$$a_{Mx,My}=\chi(\det M)\chi(c_x)\chi(c_y)a_{xy}.$$
For special-linear $M$ this is switching transport, and in general it is switching plus possible global converse. The signs $\chi(c_x)$ are an honest cocycle on the lifted group; the central $-I$ gives simultaneous negation at every vertex, trivial in the quotient of cut gauges. This explains how the group can act on the **switching class** even though its two-transitive action cannot preserve one particular tournament on the twelve sites.

At every root $r$, switch to make $r$ a source and delete it. These twelve rooted charts are all Paley(11), since special-linear projective transformations take any root to infinity. For finite $r$, the displayed change of coordinates is $x\mapsto-1/(x-r)$. It multiplies each shared comparison by the product of the character signs of the two denominators. Thus an overlap is an actual cut gauge and not merely an analogy from CRT.

## 3. A finite metagraph with exactly four height nodes

Take the folded 12-cube of cut gauges $g\in\mathbb F_2^{12}/\langle\mathbf1\rangle$. A graph edge toggles one vertex sign, so it reverses the full cut at that vertex. This is neither a single-arc reversal nor the original blue/black complement line. Quotient by projective transport together with the permitted converse. Using the signed action above with $S,T$ and $x\mapsto2x$ (a nonsquare dilation), the [exact replay](replay.js) finds:

| Distance from a source/sink presentation | Gauges | Hamiltonian paths at each gauge | Vertex toggles into the four nodes |
|---:|---:|---:|---|
| 0 | 24 | 95,095 | (1, 11, 0, 0) |
| 1 | 264 | 196,815 | (1, 1, 10, 0) |
| 2 | 1,320 | 236,447 | (0, 2, 7, 3) |
| 3 | 440 | 256,023 | (0, 0, 9, 3) |

The orbit enumeration visits exactly $2^{11}$ gauges. Every orbit has constant Hamiltonian count because its generator either relabels or relabels and takes converse. Thus it is necessary to run the subset DP at only one representative per orbit (0,1,3,11 in the specified bit chart). The orbit sizes and neighbor counts balance term by term. The weighted counts sum to $12!$, the universal cut-switch identity. The 24 gauge states in the first node are the twelve unique source gauges and their twelve sink gauges; the other nodes are the distance shells because there are positive successive entries and no edges crossing a shell. This is a new small exact control for level 11, not a generic compression theorem. Also $95,095=5\cdot11\cdot1729$, a numerical echo of the $7,13,19$ factors, not the mechanism giving the orbit count.

One extra structural reason to study the first shell is the skew conference matrix: $AA^\top=11I$ (quadratic-character correlation on $\mathbb F_{11}$ with the extra point). Thus the source gauges, represented by the rows of $I+A$, are a Hadamard frame of order 12. The root-specific sink gauge is its single-coordinate neighbor in the folded cube. This gives a genuine relation to earlier Paley/Hadamard work, while the weighted path quotient requires its own orbit and path computation.

## 4. Keep a second metagraph of path viewpoints, with two-bit edges

Label a path presentation $P$ by the unique repairing gauge $\rho(P)$. View permutations as vertices with edges for adjacent swaps. Instead of only recording whether two repaired presentations coincide, retain the shifted second moment for the four natural seam corrections. For an interior swap
$$P=(\ldots,x,a,b,y,\ldots),\qquad Q=(\ldots,x,b,a,y,\ldots),$$
toggle $a$ to align the reversed common middle edge. In the repaired gauge for $P$, the only two remaining tests for $Q$ are
$$L=a_{xb}a_{xa}a_{ab},\qquad R=-a_{ay}a_{ab}a_{by}.$$
Each is a triangle sign, with a specified ordering. Independently toggle *every* vertex in the left prefix through $x$ or in the right suffix starting at $y$ to correct the corresponding test; these block toggles preserve each common internal arc. Exactly one of the four corrections makes the joint moment positive. As always the nonzero value is $1/2^{n-1}$. At an endpoint one of the tests is absent and this reduces to the earlier one-bit reconstruction. The two bits are enough to transport the full repair gauge because all other edges of the two paths agree after correction.

A square or braid hexagon of adjacent swaps must have XOR-zero sum of the full correction labels, since each label is the difference of the two endpoint repair gauges. Discarding the left/right tags can hide this constraint. This flat path-repair connection is **not** the nontrivial central sign of the braid matrix representation in §1. The two constructions can be studied together: the knot/dessin layer transports marked charts and remembers the nonsplit sign; the local path layer transports explicitly repaired views. The four-node height quotient in §3 is an excellent hostile test: it has enough symmetry for exact enumeration, but cannot substitute for a labeled joint response when testing a protected arc move. A practical next step is to tag the two switched arcs in the earlier Chan–Pak growth boards and retain these two-bit edge responses where a path crosses either protected seam.
