# Three unlabeled graphs at the fourth additive-seam level

Assume $q=2^s\ge65536$ and the board has an optimal affine half. At the fourth cost $M_0+3q/4-2$, the bad-pair graphs have **exactly three unlabeled isomorphism types**. The [optimal-half fourth-cost theorem](https://github.com/eliottcassidy2000/math/blob/86872336b981f2895183e53f513b84ff42ee363f/research/additive_seam_fourth_cost_optimal_half_20261213.md) supplies the reduction to two edits. This note classifies and counts their masks; it does not force an optimal half at the fourth ceiling in the unrestricted class.

## Edit parameters and the exact labeled count

Let $K$ be the common fiber direction of an optimal mask, and write $a=q/8=|K|$. The two edited names $x,y$ must be in distinct fibers. Set $d=x+y\notin K$ and let their changes be $\alpha,\beta$. Then
$
\alpha|_K\ne0,\quad \beta|_K\ne0,\qquad \alpha(d)=\beta(d)=1.
$
Conversely these conditions suffice: each edit separately adds $3q/8$, and the originally good shared edge is toggled twice and saves two. Every such mask has an intact optimal half: choose a normal annihilating $d$ but not $K$ and take the side avoiding both edited names. Such a normal exists since $d\notin K$.

There are $7q^2/16$ unordered cross-fiber choices of the names. For each name, $h=q/2-4=4(a-1)$ covectors qualify: the evaluation-on-$d$ constraint leaves $q/2$, of which four annihilate $K$. For each nonzero restriction to $K$ there are exactly four qualifying lifts, by the same constraint. Thus for a fixed ordered naming of the two chosen rows, the change pairs divide as follows:

| Type | Criterion | Counts per row pair |
|---|---|---:|
| Equal changes | $\alpha=\beta$ | $h$ |
| Equal restrictions, different changes | $\alpha|_K=\beta|_K,\ \alpha\ne\beta$ | $3h$ |
| Independent restrictions | $\alpha|_K\ne\beta|_K$ | $h(h-4)$ |

Multiply each table entry by ${s\brack 3}_2\,7q^2/16$ to count its named masks. The total is ${s\brack3}_2(7q^2/16)(q/2-4)^2$.

There is no multiplicity hidden in this parameterization. Every mask differs from its baseline on at most $q$ edges, while distinct optimal masks are separated by at least $q^2/16>2q$. This is the same fiber-intersection count as for [second masks](https://github.com/eliottcassidy2000/math/blob/1d1bc1e1057e959403ef82453bfd023274e6a936/research/additive_seam_second_mask_single_row_rigidity_20261213.md). In the symmetric difference from the unique baseline, the two edited vertices each have degree $q/2-1$ (the mutual edge is not changed), and all others have degree at most two. Thus the edited names are unique. Their incident differences specify each change on every nonzero direction except $d$, where its value is already known to be one.

## Distinguish the three unlabeled types

In the final bad-pair graph the two edited vertices have degree $q/2-2$, and all others have degree at most $a+1$, so the edited pair is intrinsic. Removing it leaves six complete $a$-vertex cliques and two complete $(a-1)$-vertex cliques. The edited pair is not adjacent. In each of these eight cliques, classify each remaining vertex by its two adjacency bits to $x,y$. This gives a complete graph isomorphism invariant: cliques of the same size and profile are interchangeable and their vertices can be matched within the four bit classes.

- **Equal changes.** On every full clique the two bits are opposite: the two mixed classes have $a/2$ vertices each. On either short clique the bits agree: the $(0,0)$ class has $a/2$, and the $(1,1)$ class has $a/2-1$.
- **Equal restrictions, different changes.** The short cliques have the same profile as above. Two full cliques have opposite bits, and four have equal bits (half in each equal class).
- **Independent restrictions.** Every full clique splits equally into the four classes. On either short clique, the $(1,1)$ class has $a/4-1$ and the other three $a/4$.

To see the first two assertions, translate $x$ to zero and $y$ to $d$. On a full fiber the difference of the adjacency bits is $1+(\alpha+\beta)(z)$. If the changes are equal this is always one. Otherwise their sum is a nonzero quotient functional killing $d$, so its zero set comprises four fiber phases including both edited phases. On each short clique the pre-existing home-clique adjacency reverses this difference, making the bits agree. In the independent case the two restrictions give a surjection $K\to\mathbf F_2^2$, so every complete fiber is balanced in four classes even after affine offsets. In either short clique, the missing name is the $(1,1)$ entry in the formal extension (count its old home flag and use the isolated change to the other row). Deleting it accounts for the one-point discrepancy. These profiles are distinct and all change types occur because $\dim K\ge3$ and $d\notin K$.

A direct 64-row check of the two-edit construction (not an unrestricted fourth-cost claim at 64) exhausts all 784 change pairs at one cross-fiber row pair. The three counts are 28, 84 and 672, in agreement with the table.
