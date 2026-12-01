# Closing two qualifications in the perfect-number flip and Gewirtz rank tests

**PROVED**, December 1, 2026. These are extensions of the [earlier exact apex inversion and Gewirtz rank obstruction](README.md). Neither unrestricted problem is settled.

## A common transitive deletion always exists

Let $T,T'$ differ by reversing $u\to v$. Suppose each tournament has a vertex whose deletion leaves it transitive. Then they have a **common** such vertex.

Choose deletion vertices $a$ for $T$ and $b$ for $T'$. If $a=b$ we are done, and if either is $u$ or $v$, deleting it hides the only change. Otherwise suppose there is no common deletion. An old triangle avoiding $b$ must be destroyed and a new triangle avoiding $a$ created. As all old triangles contain $a$ and all new ones contain $b$, the changed triangles are precisely $u\to v\to a\to u$ and $v\to u\to b\to v$, respectively. Every unchanged triangle contains both $a,b$.

On the common exterior excluding $a,b$ the two transitive orders swap adjacent $u,v$, since no other comparison changes. In $T-a$, $b$ lies between $u,v$ because $u\to b\to v$. In $T'-b$, $a$ lies between $v,u$ because $v\to a\to u$. Thus both $a,b$ have identical comparisons to every site outside $\{a,b,u,v\}$. The only candidate unchanged triangle is $\{a,b,v\}$ if $a\to b$, and $\{a,b,u\}$ otherwise. In the first case all triangles of both tournaments meet $v$; in the second they meet $u$. Deleting that common vertex gives two transitive tournaments, a contradiction.

Therefore any one-arc crossing of $E_p$ with half-gap one for $p\ge3$ needs **feedback vertex number at least two at one endpoint**, even if the two nominated apexes differ. This does not rule out a flip starting in the one-apex class and leaving it.

## The ternary sign matrix has rank at least ten

Let $B=S-I$ be the 57-by-57 ternary signed link matrix in the Gewirtz model. All entries are $\pm1$, no columns are proportional (a proportional pair would induce a 55–1 route split, already excluded), and $B^2=0$. Factor $B=YQY^{\mathsf T}$ over $\mathbb F_3$ with $Q$ symmetric nonsingular of order $r=\operatorname{rank}B$ and $Y$ full column rank. The 57 projective rows $y_i$ of $Y$ are distinct.

On symmetric $r$-by-$r$ matrices take the bilinear form $\langle X,Z\rangle=\mathrm{tr}(QXQZ)$. It is nondegenerate (congruence by $Q$ is invertible, and the trace pairing on symmetric matrices in odd characteristic is nondegenerate). For $W=\mathrm{span}\{y_i^{\mathsf T}y_i\}$ this form has rank one: the displayed generating tensors have Gram entries $B_{ij}^2=1$. It follows that $\dim W-1=\dim(W\cap W^\perp)\le r(r+1)/2-\dim W$, or
$$
\dim W\le \left\lfloor \frac{r(r+1)/2+1}{2}\right\rfloor .
$$

Choose $r$ independent columns of $B$ as linear coordinates on the rows, so all coordinates are signs. Normalize the first sign to $+1$ and view the 57 projective rows as points in the sign cube of $r-1$ variables. Congruence and normalization preserve the tensor dimension, which is the rank of evaluations of squarefree monomials through degree two (squares are constant). Take a greedy independent basis of evaluation columns in degree-then-lex order. It has 57 members, since the squarefree monomials span all functions on the full sign cube (products of the factors $(1\pm x_j)/2$ separate its points). Every selected support has all of its subsets selected: multiply the earlier dependence of a missing subset by the complementary monomial. Each term remains earlier, since overlaps reduce degree under $x_j^2=1$, and for equal degrees adjoining a common disjoint set preserves lexicographic order. This would contradict selection of the original support.

The constant and all $r-1$ linear columns are independent by the choice of the coordinate columns. Hence the selected quadratic pairs make a graph on $r-1$ variables with at most $\dim W-r$ edges, and every selected support of size at least two must be a clique. The [colex clique bound](https://arxiv.org/abs/math/0602191) bounds their total. For $r=8$ there are at most 10 edges on 7 variables, and the extremal clique collection is a 5-clique and two isolates: 34 supports including the empty set. For $r=9$ there are at most 14 edges on 8 variables, and a 5-clique, one vertex attached to four of it, and two isolates yield the bound of 50. Both are below 57. Ranks below eight were excluded in the earlier note. Thus $10\le r\le28$ in **both** form types. If rank ten actually occurs, the same bound shows that at least 15 quadratic pairs must be selected (14 on nine variables allows at most 51 supports); the possible quadratic evaluation ranks are 25 through 28.

The common-apex lemma and the rank-eight/nine exclusion grew from the same design question: preserve the **whole** collection of pair comparisons, not a nominated coordinate or a single scalar defect. This argument uses only the stated signed-chart assumptions, not that a Moore graph or a Gewirtz lift exists.
