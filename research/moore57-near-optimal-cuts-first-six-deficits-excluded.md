# A six-integer hole below the hypothetical degree-57 Moore cut ceiling

[Gauss's gluing lower bound](./moore-filtration-gluing-spectral-parity-and-rounding.md) gives a conditional cut ceiling 52,800 and forces the 1650|1600 perfect coloring at equality. The integer defects cannot in fact approach that ceiling continuously: **cut sizes 52,794 through 52,799 are impossible** in any degree-57 diameter-two Moore graph. At size 52,793 the only possible oriented defect pattern is the weighted closed star of one vertex. These are necessary conditions for a hypothetical graph, not its construction or nonexistence.

## Integral defect equation

Let A be adjacency, B=A+8I, n=3250, and let x∈{±1}^n carry a cut of size 52800−d. Complement to set s=Σ x≥0. The Moore identity gives B²=15B+J and B1=65·1. Hence

    xᵀBx=50+4d,
    ||Bx||²=750+60d+s²,
    3250≤||Bx||²,            ||Bx||²≥(65s)²/3250,
    ||Bx||²≡3250 mod 8.

The last condition uses oddness of every Bx coordinate. Put z=(Bx−1)/2 and δ=(s−50)/2. Then z is integral and

    Az=7z+δ·1,   Σz=65δ,   ||z||²=δ²−15δ+15d.

In particular ||z||²≥65|δ|. For d=1,...,7, the possible s from the three displayed scalar bounds (before this last inequality) are respectively

    ∅; {50}; {52}; {50,54}; {48,52,56}; {50,54,58}; {48,52,56,60}.

## A girth-five support bound and its application

For any induced subgraph D on m vertices, the row sums of A_D² are at most m−1: the length-two walks from a vertex other than immediate returns have distinct endpoints outside that vertex and its neighbors (no triangles or quadrilaterals), and the degree counts the returns. Thus the adjacency spectral radius is at most √(m−1). If z has some positive entries, on that induced support its positive part satisfies A_D z_+≥7z_++δ·1. On the negative support the corresponding lower inequality has −δ. In particular when δ=0, any nonzero z of sum zero requires at least 50 sites of each sign. It costs at least 100 in squared norm. For d≤6, the options with s=50 have ||z||²=15d≤90 and are excluded (except d=0).

For d≤6, all nonzero-δ options in the table fail ||z||²≥65|δ| except (d,s)=(5,48). At (5,48), δ=−1 and ||z||²=91. At d=7 the surviving nonzero cases by the same inequality are s=48 and s=52, both with |δ|=1.

Whenever |δ|=1, orient w=sgn(δ)z, so Σw=65 and Aw=7w+1. The *negative* support of w must have at least 37 vertices, since on it the nonnegative magnitude vector satisfies A_D w_-≥7w_-−1≥6w_- by integrality. But ||w||²−65≥2 times the number of negative sites, and in every listed case with |δ|=1 this excess is at most 56. Thus w≥0.

This leaves a short exact local test. For w integral, nonnegative and of mass 65, Aw=7w+1. A positive weight at least two forces every neighbor also to have positive weight, since any zero vertex sees total weight one. At such a heavy vertex all 57 neighbors therefore contribute at least one unit, so its weight is at least eight. It alone contributes at least 56 to ||w||²−65. This excludes the d=5 option and also the d=7,s=52 option: their excess is 26. At d=7,s=48 the excess is exactly 56, so there is one weight eight and the other 57 nonzero entries are all ones at its neighbors. The pattern is exactly w=B e_v. It is a permitted defect pattern at the linear level; no existence of a spin vector realizing it is asserted. The nonnegative excess is strictly positive in all three cases, so a heavy vertex must exist.

Thus a graph with no perfect coloring of the equality type actually has max cut at most 52,793 and gluing error at least (92625−52793)/92625. A graph tight at 52,800 retains the original stronger equality description. The new interval exclusion relies on triangle-free and four-cycle-free geometry plus integrality, not just on the eigenvalues. Related carriers are the [fixed named comparison's cut certificate](./gilbreath-tight-reserve-simple-query-majority-threshold.md), the [symmetric transport partition gluing](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md), and the [Pell tree's no-four-cycle exclusions](./hexagonal-farey-square-sum-induced-pell-trees.md), where each problem has a different reason a small hidden support cannot pay the full balance equation.
