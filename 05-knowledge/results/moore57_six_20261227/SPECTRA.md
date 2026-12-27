# What changes modulo 71 when the six projections have two roots?

**PROVED.** Consider an ambiguous component from [the reconstruction theorem](ROOTS.md) with $5k$ slots per color. For either internal root $D$, the two eigenvalue tests on its $20k$ vertices reduce to three tests on the $4k$ vertices of the underlying colored cover $H$. Let $A$ be the adjacency of $H$. All values here are in $\mathbb F_{71}$.

| Internal eigenvalue $\lambda$ | Even under simultaneous sign exchange | Odd under simultaneous sign exchange |
|---:|---:|---:|
| $7$ | $39$ | $18$ |
| $-8$ | $-2$ | $18$ |

Each entry is the required eigenvalue of $A$, with exactly the same nullity as the indicated sector of $D-\lambda I$.

## Two signs, three tests

The simultaneous exchange flips both the vertex signs on $S$ and the two mates over every edge on $R$. This is an automorphism of $D$. In the even sector keep the common value on each pair. Let $B$ be the unsigned vertex-edge incidence matrix of $H$. The equations on vertex values $u$ and edge values $v$ read
$$
 \lambda u=Bv,\qquad (\lambda-1)v=B^t u,\qquad BB^t=3I+A.
$$
In the odd sector orient each edge $ab$, using as representative the link from $a_+$ to $b_-$. Keep the value at the positive vertex and on that link. With $M$ the signed incidence, positive at $a$, the equations are
$$
 \lambda u=Mv,\qquad (\lambda+1)v=M^t u,\qquad MM^t=3I-A.
$$
Thus the required eigenvalues of $A$ are $\lambda^2-\lambda-3$ and $3-\lambda^2-\lambda$ respectively. The edge values are uniquely reconstructed. For the other labelled root the even sector is identical and the odd sector replaces $M$ by $-M$. Since $\lambda(\lambda+1)=56$, the odd test at $18$ is shared by both eigenvalues.

## A constraint on two completions with the same quadruples

**PROVED conditional on two Moore completions.** Suppose exactly the same exterior array $N$ with labelled rows is completed in two ways, possibly using different exterior edges or different groupings, with internal roots $D,D'$. On every component where the choice changes, **every vector in $\ker N$ is even under simultaneous sign exchange.** In particular $D,D'$ act identically on this kernel.

Subtract branch means, which are already even and whose sum vanishes by summing the rows. The remaining space $W$ of mean-zero kernel vectors is invariant under both $D$ and $D'$. Indeed extend a vector by zero. Its adjacency image is again supported on the selected leaves and so is its second image by the Moore equation. Its first image therefore has zero branch sums and satisfies the same exterior equations. Also $D^2+D=56I$ on $W$.

On the changed odd sectors, in the preceding coordinates,
$$
 D=\begin{pmatrix}0&M\\M^t&-I\end{pmatrix},
 \qquad D'=\begin{pmatrix}0&-M\\-M^t&-I\end{pmatrix}.
$$
For $f\in W$ put $h=(D-D')f$. It lies entirely in these sectors. Then $(D+D'+2I)h$ is in $W$ and supported only on $S$ in the changed components. They involve at most 50 sheets per color in total, so this support has at most 80 slots. [The 119-slot bound](PARALLEL.md) forces this vector to vanish. Thus $h$ has only edge coordinates. Its image under $D+I$ lies on the same at most 80 vertex slots, so also vanishes. Now $D(D+I)h=56h$ forces $h=0$. On the changed odd sectors $(D-D')^2=4(D^2+D)$, so $f$ vanishes there. This proves the claim.

## Finite controls on the spectral reduction

The [checker](check_spectra.py) enumerates all connected covers $H$ on one through five sheets up to simultaneous conjugation, with colors fixed. Gauge the three edges from color zero to identity, and choose representatives of the three remaining permutations successively under the stabilizer of the preceding choices. The transitivity test is closure from one sheet. The three counts mark nonzero nullity, and need not be disjoint.

| $k$ | Connected representatives | $39$ | $-2$ | $18$ |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 |
| 2 | 7 | 0 | 0 | 0 |
| 3 | 41 | 0 | 19 | 0 |
| 4 | 604 | 24 | 47 | 12 |
| 5 | 13753 | 132 | 1598 | 132 |

Run `python3 -B check_spectra.py` for [the output](check_spectra.out). A single component in this range has at most 100 vertices, so no vector supported there alone can be a global interpolation obstruction even when it passes an internal test. The table shows why relying only on the internal equations would give a different answer.
