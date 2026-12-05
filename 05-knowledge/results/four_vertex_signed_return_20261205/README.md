# The four-vertex signed return: two even bits and one missing odd bit

Compare [Figure 3 of the four-sphere preprint](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/paper.pdf#page=15) and [the shifted spanning-path response](../spanning_switch_second_moment_geometry_20261205/README.md). Polygon 3 in the paper has one zero-twist self-match (bar 12) and one zero-twist external match which reverses the fiber (bar 45). The return in the chosen integral bases is $J(-J)=I$ with $J^2=-I$. Here is a four-vertex model of that relative sign, not an identification of the actual torus maps or their domains with a tournament.

Write $a_{ij}=+1$ for an arc $i\to j$, $-1$ otherwise, with $a_{ji}=-a_{ij}$. The three pairs of opposite edges of the tetrahedron give
$$p_1=a_{01}a_{23},\quad p_2=a_{02}a_{13},\quad p_3=a_{03}a_{12}.$$
Treat $p_iJ$ as a two-state transport. Each projects to the same quarter-turn modulo the central sign. Switching vertices by signs $g_i$ multiplies every $p_i$ by $g_0g_1g_2g_3$; their **relative** signs are therefore canonical under cut switches. The two-step return
$$ (p_iJ)(p_jJ)=-p_ip_j I $$
is $I$ exactly when the signs are opposite. For channels 1 and 2 the relative sign $p_1p_2$ is literally the signed product along the cycle $0,1,3,2,0$ (two of the four comparisons reverse the ascending orientation). The three pair returns have product $-I$: all three cannot be $I$, and exactly zero or two of them are. The statement about zero or two is for this marked convention, not a claim about arbitrary matrices arising from transport.

Normalize the path $0\to1\to2\to3$. Then $p_1=1$, and $p_2=a_{02}a_{13}$, $p_3=a_{03}$. The four-vertex cube now shows two interpretations:

1. **Interior swap probe.** Compare $(0,1,2,3)$ and $(0,2,1,3)$ after toggling vertex 1, which repairs the reversed middle arc. The left and right residual tests are $a_{02}$ and $-a_{13}$. The $I$ return occurs exactly when these tests agree (both pass or both fail). It says the two sides agree *after the prescribed sign correction*, not that both pass without further correction. In the all-fail case, toggling vertex 2 instead repairs both.
2. **Raw cyclic packet.** For the four cut paths of $0,1,3,2,0$, the unshifted second moment, scaled by the eight gauges, is 4 for the $I$ return and 16 for the $-I$ return: for $p_1p_2=-1$ their repair gauges are all different and for $+1$ they all coincide. The torus signed return and the raw simultaneity statistic are measuring opposite signs. It would be wrong to call $I$ simultaneous unshifted path closure.

The exact height table, checked by enumerating the 24 permutations on each of the eight marked boards, is:

| $p_2$ | $p_3$ | Pairs of channels giving $I$ | Possible path counts of the two marked boards |
|---|---|---|---|
| $+$ | $+$ | none | $1,5$ |
| $-$ | $+$ | $12,23$ | $3,3$ |
| $+$ | $-$ | $13,23$ | $5,5$ |
| $-$ | $-$ | $12,13$ | $5,5$ |

On the face $a_{03}=+1$ the two chord flips have heights $1,3,3,5$. The $J,-J$ outputs are the two height-three states, interchanged by switching which chord is reversed. These are the two normalized cyclic-triangle charts from the [earlier $S_2\times S_3$ note](../derived_tournament_reciprocity_20261205/README.md). Equivalently the signed matrix Pfaffian has absolute value three exactly in that row, since $\operatorname{Pf}(A)=p_1-p_2+p_3$. But *all* three pair-return signs can agree for a 1-path and a 5-path board. One additional odd loop, e.g. the signed triangle $012$, separates them: its sign is $-a_{02}$ in the marked chart and recovers the remaining chord bit. This is the smallest reminder that an even-loop return certificate, even a complete one at four sites, is not an absolute Hamiltonian-height certificate.
