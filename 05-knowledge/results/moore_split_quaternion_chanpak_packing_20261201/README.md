# Split and compact rotations on Moore cuts; an exact inventory jump over 21

**Scope.** Exact algebra for any diameter-two Moore graph, conditional at degree 57; an exact tournament flip and a small-core reduction of the two known Chan–Pak gaps. These are connections, not proofs of Moore nonexistence or of the full Chan–Pak conjecture.

## 1. The three number systems occur at different levels of the same cut

Inherit the [rooted contact equation](../moore57_branch_rank_and_binary_code_20261201/README.md) and the [55 deformation](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md). Let $B$ be the adjacency on the leaves of a rooted Moore graph of degree $d$, restricted to the real space $W$ of zero sums on each branch. Each matching respects the branch-zero condition; $B^2+B=(d-1)I$ there. Set
$$t=\sqrt{4d-3},\qquad U=(2B+I)/t,\qquad U^2=I.$$
Thus the algebra of a single nontrivial $U$ is split-complex, with orthogonal projections $(I\pm U)/2$; their product is zero. This is the precise contact analogue of $(1+L)(1-L)=0$. Over the reals the spectral sign is split, not complex.

Now cut the branches into two groups, and let $Z$ be $+I$ on one group and $-I$ on the other. Write $S=(U+ZUZ)/2$ and $C=(U-ZUZ)/2$. Then
$$S^2+C^2=I,\qquad SC+CS=0,\qquad ZS=SZ,\quad ZC=-CZ.$$
Here $S$ is the two internal responses and $C$ is the centered actual cross-contact map together with its transpose, normalized by $2/t$. On a nonzero eigenvalue $\sigma^2$ of $C^2$, the self-adjoint involutions $Z$ and $X=C/\sigma$ anticommute. Take an orthonormal basis on one side and transport it with $X$. On every resulting real two-plane,
$$Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
J=ZX=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.$$
Thus the cut reflection produces the **split-complex** generator and its composition with reciprocal cross-transport produces an actual **complex structure**: $J^2=-I$. The four matrices $I,Z,X,ZX$ span the **split** quaternion algebra $M_2(\mathbb R)$, not Hamilton's division algebra. The difference is the signature: $Z^2=X^2=+I$. After scalar extension to $\mathbb C$, the real span of $I,iZ,iX,-ZX$ gives Hamilton's quaternions: three anticommuting imaginary units with squares $-I$. The change uses a complex scalar, so it is not an extra operation on real contacts. [Clifford-algebra background](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/m273.pdf).

**A check for claims of a genuine quaternion symmetry.** Two independent real orthogonal complex structures on the *same* invariant contact space must actually anticommute. If they do, for any unit vector $v$ the vectors $v,J_1v,J_2v,J_1J_2v$ are orthonormal and span an invariant four-plane. Split off its orthogonal complement and repeat; the dimension must be divisible by 4. Merely drawing three phases or finding two unrelated cuts does not do this. In a single crossing system with rank $r$ across the cut, the real crossing space has dimension $2r$ and therefore a genuine anticommuting second complex structure there would require $r$ even.

**Imbalance that a cut cannot transport.** If $x$ is an eigenvector of $S$ on one side with eigenvalue $\lambda$ on a crossing mode, $Xx$ has internal eigenvalue $-\lambda$ on the other side. In the pair $(x,Xx)$ the global $U$ has matrix $\left(\begin{smallmatrix}\lambda&\sigma\\\sigma&-\lambda\end{smallmatrix}\right)$, with $\lambda^2+\sigma^2=1$. Each crossing pair carries one global $+$ and one global $-$ mode. In degree 57 the branch-zero ranks are $1672,1463$, so **every cut leaves a signed excess of 209 positive modes in its noncrossing kernel**. More precisely, the two multiplicities on that kernel are $1672-r$ and $1463-r$. This interprets the rank defect already used in the cut bounds, not a new contradiction.

## 2. Why the primes {2,3,5,7} split into two pairs

There are two different ways for the centered relation $x^2+x-(d-1)$ to become special over a prime field. A root becomes zero if $p\mid d-1$. For odd $p$ the two roots collide if $p\mid 4d-3$. These are disjoint here because the discriminant is $1$ modulo every divisor of $d-1$. At $2$ the derivative is $1$, so the collision test is unnecessary.

| Degree | $d-1$ | $4d-3$ | Primes with a zero root | Primes with a repeated root |
|---:|---:|---:|---|---|
| 2 | 1 | 5 | none | 5 |
| 3 | 2 | 9 | 2 | 3 |
| 7 | 6 | 25 | 2, 3 | 5 |
| 57 | 56 | 225 | **2, 7** | **3, 5** |

The fourth row captures the requested prime set **exactly**. At 2 and 7 the augmentation relation is $A(A+I)=0$ with two distinct roots: the split-complex zero-product mechanism, expressed using idempotents (in characteristic 2, one cannot divide by 2). At 3 and 5 it is $(2A+I)^2=0$ on augmentation: a **dual-number relation**, not a complex or quaternion one. It may reduce to scalars on a subspace. The same tests apply to the branch-zero matrix.

In degree 57 the zero-root channel on the full augmentation space has rank 1520 at 2 and 1729 at 7, since the rational eigenvalues $-8,7$ reduce to zero at the respective primes and their gap 15 is a unit at both. Here “rank of the channel” means dimension of the kernel of $A$ on augmentation, not rank of $A$. At 7 the all-ones mode is separate (3250 is a nonzero residue), with eigenvalue 1, so **the full adjacency must have rank 1521 mod 7**. The gap primes 3 and 5 are where this separate projector argument fails. At 11 both roots survive and split, giving the distinct pentagon/Fibonacci matching in the preceding note.

## 3. The difference between 1/3 and 5/21 is which choices coexist

The [Rédei–Berge odd-cycle formula](https://arxiv.org/abs/2307.05569) is $H(T)=\sum_P2^{|P|}$ over vertex-disjoint packs of directed odd cycles, including the empty pack. It separates individual inventory from compatibility.

* $H=1$: no directed odd cycle, equivalently a transitive tournament. Flip the long arc of the transitive three-vertex order and get a single directed triangle: $H=1+2=3$.
* $H=5$: two directed triangles that overlap, so the only packs are empty or singletons. The strongly connected four-vertex core is unique up to isomorphism. Two **disjoint** triangles instead contribute $1+2+2+4=9$, not 5.
* These belong to the entire one-backward-arc family. Reverse one arc in a transitive order, with $m\ge1$ internal vertices between its endpoints. Every directed cycle uses that arc, and an odd cycle chooses an odd subset of the $m$ in-between vertices. Thus $H=1+2^m$. This gives 3, 5, 9, 17, 33, and skips 7 and 21. The family is not the full spectrum; even 11 cannot be obtained by ordered joins of these cores (as a prime, it would have to be one of the generator counts). Conversely every Fermat prime occurs directly here. At odd endpoints, the arithmetic $21=2\cdot5+11$ explains the opposite level-11 residue character from 5, since 2 is a nonsquare mod 11. It does **not** forbid tournament counts: both 5 and 19 occur, and 19 and 21 have the same negative twist sign.

There is a sharper local contrast than just $5\leftrightarrow9$ and $19\leftrightarrow23$. On six vertices let a mask bit be 1 for the descending arc of the lexicographic unordered pair. The single reversal $\{1,3\}$, masks **20 and 84**, has
$$(c_3,c_5,p_{3,3})=(5,4,0)\ \longleftrightarrow\ (5,4,1).$$
The triangle $0,1,3$ is replaced by $1,2,3$; the latter is disjoint from the retained $0,4,5$. The 5-cycle $0,1,3,4,5$ is replaced by $0,2,3,1,5$; three others are untouched. Thus the flip preserves the individual cycle counts **at every odd length** and adds just one disjoint pack. The count goes from $1+2(9)=19$ to $1+2(9)+4=23$. **At this same inventory, 21 would need half a disjoint pair.** More generally with nine individual odd cycles, no amount of higher packing can yield 21, since all contributions after the singleton terms are multiples of 4. By comparison the earlier five-vertex flip 4 to 260 crosses 7 by changing the single-cycle inventory from $(2,0)$ to $(3,1)$ and never adding a pair. One gap is crossed by changing available cycles, the other can be crossed by changing only their compatibility.

This does not rule out other inventories for 21. The existing global exclusion becomes exact via ordered strong components and [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3): order at least 5 forces $H>7$ in a strong core, and order at least 7 forces $H\ge25$. Strong components form an ordered join, so their path counts multiply. A putative 7 must occur in one core of size at most 4, and those have only 3 or 5 as nontrivial counts. A putative 21 either contains a factor-7 core or is itself one strong core of size at most 6. The exact replay checks each such core by two methods and finds:

| Strong order | $H$ values at most 23 |
|---:|---|
| 3 | 3 |
| 4 | 5 |
| 5 | 9, 11, 13, 15 |
| 6 | 15, 17, 19, 23 |

Thus 1 and 3 describe independent identity/triangle moves, and 5 is the first overlapping core. The multiplication rule sends **1 to 3 and 7 to 21**, not 5 to 21. It explains why the missing 7 keeps 21 from being inherited, while size-six packing compatibility explains a concrete way that 21 can be skipped. Neither is a modular exclusion that would prohibit all multiples of 7.

## 4. A finite core bank and the remaining proof targets

The user's earlier $p$ and $7p$ target program can be sharpened to an exact equivalence once the three exceptional composite seeds are supplied. Replay provides literal $(n,\mathrm{mask})$ witnesses for $49$ at $(7,381726)$, $63$ at $(8,263674393)$, and $343$ at $(8,196301883)$; it also checks $35$ at $(7,350623)$.

Given these, the full conjecture is equivalent to finding a strong tournament for every odd prime $p\ne7$, and for every $7p$ with prime $p\ge5$, $p\ne7$. Necessity follows from component factorization and the impossibility of 7. For sufficiency, factors other than 7 are supplied by the first rail. An even power of 7 is supplied by copies of 49; an odd power of exponent at least three is supplied by 343 and copies of 49. A lone factor 7 pairs with any available prime at least 5 by the second rail, or with two 3's via 63. The only uncovered positive odd integers are then 7 and 21. This is a proof-target reduction, not a construction of all those strong cores.
