# Integral homology from the two rectangular flow axes

The same two-axis lattice occurs on both sides of the question. An integral circulation on $K_{a,b}$ is an $a$-by-$b$ integer array with all row and column sums zero. Write $I_s$ for the zero-sum lattice on $s$ sites, rotated by an $s$-cycle. The circulation lattice with its two rotations is $I_a\otimes I_b$. It is also the top homology of the join of an $a$-point and a $b$-point set, since this join is precisely $K_{a,b}$. The join of more finite sets retains all of their cyclic actions, giving an actual extension of the rectangular model. The clique flow lattice instead uses an exterior square of a single zero-sum lattice. [Repo's Kuratowski flow calculation](../pollock_gauss_circle_gap_spectrum_20261129/KURATOWSKI-RANK-36.md)

## A link determined by the simplex degrees

Keep the leading terms of $\sum_i S_{d_i}(x_i)$ for weights $1/d_i$. The resulting polynomial is $\sum_i x_i^{d_i}/d_i!$. An invertible diagonal change of complex coordinates removes the factorials. Write $L_D$ for the link of the resulting isolated singularity $\sum_i z_i^{d_i}=0$. For $k$ variables its real dimension is $2k-3$. This operation retains the degrees while discarding lower coefficients and integer indices. [Construction and rational ranks](DIMENSIONS.md)

**CITED input.** In the one-variable case the Milnor fibre consists of $d_i$ cyclically permuted points. Its reduced integral homology is $I_{d_i}$. Integral Thom–Sebastiani identifies the middle Milnor lattice for the sum with $P_D=\bigotimes_i I_{d_i}$, with monodromy $h$ acting by the simultaneous rotations. Each join shifts the homology degree by one. For $k\ge3$ the middle link group $H_{k-2}(L_D;\mathbb Z)$ is the cokernel of $1-h$ on this lattice. Indeed the Wang sequence of the Milnor fibration gives that cokernel as the $(k-1)$st homology of the link complement. Alexander duality there and integral Poincaré duality on the closed oriented link identify it with $H_{k-2}(L_D)$. The Milnor fibre has reduced homology concentrated in degree $k-1$. [Integral Thom–Sebastiani theorem, Theorem 2.1](https://academicweb.nd.edu/~lnicolae/anatomy.pdf) · [Milnor fibration and link homology](https://arxiv.org/abs/2405.03475)

**PROVED using these inputs.** For $D=(2,3,6,18,36)$,

$$
H_3(L_D;\mathbb Z)\ \cong\ \mathbb Z^{162}\ \oplus\ (\mathbb Z/2)^8.
$$

One step earlier, for $D=(2,3,6,18)$, the corresponding group is $\mathbb Z^8\oplus(\mathbb Z/3)^2$ in degree two. The two torsion primes come from the successive ratios $18/6$ and $36/18$. The proof also shows when earlier integral information must be carried to the next step.

### The calculation for any divisible next degree

Let $P$ be a free abelian group of finite rank with an automorphism $h$ satisfying $h^m=1$. Write $P_h=P/(h-1)P$, $P^h=\ker(h-1)$ and $N_m=1+h+\cdots+h^{m-1}$. Set $Q=P\otimes I_m$ with the diagonal rotation. Then

$$
Q_h\cong P/N_mP,\qquad Q^h/N_m Q\cong\operatorname{tors}(P_h).
$$

In expressions involving $Q$, the symbols $h,N_m$ denote its diagonal action and its norm. For the first formula write $I_m$ as the cyclic module $\mathbb Z[t]/(1+t+\cdots+t^{m-1})$, via multiplication by $t-1$ in $\mathbb Z[C_m]$. Taking diagonal coinvariants imposes $t=h^{-1}$ on $P$, and $\sum h^{-j}=N_m$. Since $P^h$ is a saturated sublattice and $N_mP$ has full rank there, the torsion of this quotient is precisely $P^h/N_mP$. Its free rank is $\operatorname{rank}(P)-\operatorname{rank}(P^h)$.

For the second formula put $B=P\otimes\mathbb Z[C_m]$ in the augmentation sequence $0\to Q\to B\to P\to0$. Untwisting each summand by the corresponding power of $h$ makes $B$ an ordinary cyclic permutation of $m$ copies of $P$. Its norm identifies $B_h$ with $B^h$, both copies of $P$. Under this identification the map from $B^h$ to $P^h$ is $N_m$, while $B_h\to P_h$ is the quotient. Thus $Q^h$ corresponds to $\ker N_m\subset P$. Right exactness of coinvariants says that the image of $Q_h$ in $B_h$ is $(h-1)P$, so $N_m Q$ corresponds to that subgroup. Finally $N_m:P_h\to P^h$ is an isomorphism after tensoring with $\mathbb Q$, and its target is torsion-free. Its kernel is precisely $\operatorname{tors}(P_h)$, as required.

| $D$ | Period used | Rank of $P_D$ | Fixed rank | Torsion of coinvariants | $P_D^h/N_{\rm period}P_D$ |
|---|---:|---:|---:|---|---|
| $2,3$ | 6 | 2 | 0 | 0 | 0 |
| $2,3,6$ | 6 | 10 | 2 | 0 | 0 |
| $2,3,6,18$ | 18 | 170 | 8 | $(\mathbb Z/3)^2$ | 0 |
| $2,3,6,18,36$ | 36 | 5950 | 162 | $(\mathbb Z/2)^8$ | $(\mathbb Z/3)^2$ |

Initially the two eigenvalues are primitive sixth roots. Their characteristic polynomial $X^2-X+1$ takes value 1 at 1, so $1-h$ is unimodular. For the later steps use $N_{18}=3N_6$ on the second row and $N_{36}=2N_{18}$ on the third. The last column shows in particular why one cannot always replace the norm image by the entire fixed lattice at subsequent ranks. This computation is integral even though the growth exponent and the resonance multiplicity in the arithmetic construction are rational data.

**Independent finite check.** The replay takes Kronecker products of the ordinary integral cyclic actions and computes Smith forms of the norm matrices on the old lattice. The nonzero Smith entries for the last three extensions are respectively the empty list, $3,3$, and eight copies of 2. The largest matrix has 170 rows. [Replay](replay.py)

**Where this meets the smooth-sphere list.** The two different dimension-five links obtained by identifying upper-rank variables have nonzero $H_2$. The link for all five variables has the displayed nonzero $H_3$. These are explicit topological exclusions before one can ask about smooth structures on a homotopy sphere. Conversely the Euler characteristic alone cannot even detect this free and torsion homology in the seven-dimensional example. The marked cone recovers it in local degree four. [Rooted count and local homology](SHELLS.md)
