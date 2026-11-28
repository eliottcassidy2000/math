# Nested pentagon patterns and a break in affine symmetry

The [pentagon residual formulation](../moore_pentagon_residual_spectrum_20261128/README.md) gives a common choice of layers for all three degrees. Fix a pentagon, put $q=d-2$, and index its five boundary classes by $j\in\mathbb Z/5$. The first layer is the core. The second is a $q$-fold lift of the pentagram: two matching links at every boundary vertex. The third is the array of $q(q-1)$ rows, with a row giving the five boundary symbols of an exterior vertex. The final layer consists of the edges on the rows; the paired symbols of the array do not prescribe those edges.

| Moore degree | Core | Boundary | Exterior | Required row degree |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 5 | 5 | 0 | not applicable |
| 7 | 5 | 25 | 20 | 2 |
| 57, conditional | 5 | 275 | 2970 | 52 |

### What can still be copied

Petersen closes after the boundary: the second pentagon is uniquely forced and the matching takes cycle edges to diagonals. Hoffman–Singleton takes five copies of that boundary pentagon. Around a core in the standard pentagon/pentagram model, write the exterior rows as
$$
z_j=sj+b,\quad (s,b)\in\mathbb F_5^\times\times\mathbb F_5.
$$
For instance in the construction with edges $P_i(x)Q_k(x+ik)$ take core $P_0$; a row from $P_i(x)$, $i\ne0$, has coordinate $z_j=(j-x)/i$. Its two row neighbors have the same $s$ and intercepts $b\pm s$. So Hoffman–Singleton adds exactly four pentagons, one per nonzero slope. The replay checks both this formula and the entire row transport. This agrees with [Hafner's Hoffman–Singleton model](https://www2.math.ethz.ch/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf).

A genuine degree-57 analogue of the first three layers is available: take 55 boundary pentagons, one per symbol in $\mathbb Z/55$, and the very same formula in $\mathbb Z/55$, for $0\ne s\in\mathbb Z/55$. Index the five columns by $0,\dots,4$; all their nonzero differences are units modulo 55, so every unequal pair of symbols occurs once in every coordinate pair. This includes zero-divisor slopes. Hence the inner algebraic pattern really *does* copy through the array. It fails at the edge layer: even without requiring symmetry, a slope block of size 55 cannot support the required degree 52 by itself. In a girth-five graph with minimum degree 52 the ball of radius two has at least $1+52+52\cdot51=2705$ vertices. Thus inter-slope edges are mandatory if one chooses this array.

There is also a label-independent change at the interface. Let $X$ be the row-to-boundary incidence and $B$ the adjacency of the boundary lift. On boundary vectors balanced in each column, $X^\mathsf T X=(q+1)I-B-B^2$. In Hoffman–Singleton, $q=5$ and $B$ is five pentagons. The balanced space has dimension 20, but its four dimensions coming from differences of constant functions on boundary pentagons are killed by $X$ (eigenvalue 2 for $B$); all other balanced dimensions survive. At degree 57 the form is positive definite, regardless of the boundary cycle type, so all 270 balanced dimensions survive. Thus the extra slope edges do not merely carry copies of the old local dependencies.

### Translation can propagate only in two ways; inversion cannot propagate with it

Consider the affine degree-57 chart above. Suppose the final row edges preserve simultaneous symbol translations $z_j\mapsto z_j+t$. The argument below also works for any completion whose automorphisms include a cyclic group of order 55 acting freely off the pointwise fixed core. We prove a restriction on that ansatz, not on an arbitrary degree-57 graph. For related general automorphism restrictions see [Mačaj and Širáň](https://www.sciencedirect.com/science/article/pii/S0024379509003735).

For each nonzero shift $t$, let $u(t)$ be the number of nontrivial vertex orbits with an edge of step $t$. Each orbit either contributes all 55 such vertex-to-shift arcs or none. On the fixed core no vertex is adjacent to its own image; in a boundary class there are no internal edges either. Only the 54 row orbits can contribute. Each of those can carry at most one undirected step $\{t,-t\}$: two steps $a\ne\pm b$ would make the four-cycle $x,x+a,x+a+b,x+b$. In the affine chart each orbit is one slope block.

Let $P_t$ be the translation matrix, and $T_7$ its trace on the $+7$ eigenspace of the full Moore adjacency $A$. The $+7$ and $-8$ spaces are rational because their eigenvalues and $A$ are rational, so their traces for $P_t$ are integers (rational algebraic integers). The two traces sum to 4, since exactly five vertices are fixed and the all-ones subspace contributes 1. Therefore
$$
55 u(t)=\operatorname{tr}(AP_t)=57+7T_7-8(4-T_7)=25+15T_7.
$$
In particular $u(t)\equiv1\bmod3$. The character trace is constant on generators of a fixed cyclic subgroup: raising roots of unity to a coprime power is a Galois conjugation of a rational trace. Let $u_5,u_{11},u_{55}$ be the values for each possible order of shift. There are 2, 5, 20 undirected steps of these orders; the total number of orbits containing internal edges is
$$
E=2u_5+5u_{11}+20u_{55}\le54.
$$
Averaging $\operatorname{tr}(AP_t)$ over the full translation group gives $2E$. On the other hand the invariant subspace has dimension $5+59=64$ (one per orbit), so if $v$ is the dimension of its $+7$ part then the trace there is $57+7v-8(63-v)=15v-447$. Since all three $u$ are at least 1, $54\le2E\le108$; the even integers of shape $15v-447$ in that interval are just 78 and 108. Substituting $u_j=1+3k_j$ and using nonnegativity gives exactly
$$
(u_5,u_{11},u_{55})=(7,1,1)\quad\text{or}\quad(7,4,1).
$$
There must be exactly 39 or 54 occupied row orbits respectively. In particular **exactly one** orbit must carry each primitive undirected step.

Hoffman–Singleton preserves simultaneous translations and the symbol reflection $z_j\mapsto-z_j$ in the chart above; the reflection sends $(s,b)$ to $(-s,-b)$ and takes allowed steps to their negatives. At degree 57 it would pair all 54 slope blocks without fixed points because 55 is odd. For every step the orbits that carry it would come in pairs, contradicting the forced odd $u_{55}=1$. Therefore **the affine degree-57 address book cannot be completed while preserving both the translations and symbol negation that work in Hoffman–Singleton**. Translation by itself is not excluded. Nor does this show that every degree-57 graph admits the affine chart. More generally, any automorphism commuting with the translations and preserving the core must fix the 20 distinct row orbits carrying primitive internal steps setwise.

Thus the finite nesting has a precise fault line: Petersen ends at the matching, Hoffman–Singleton adds independent slope cycles, and the affine degree-57 attempt can still copy the array but must couple the slopes and break at least one of the two old label symmetries. A next search in the translation-only ansatz can preassign the two internal-step profiles before testing the cross-slope matchings.

Replay: `node replay.js` verifies the two affine arrays, the exact degree-seven row completion and its reflection, and the two allowable integer profiles.
