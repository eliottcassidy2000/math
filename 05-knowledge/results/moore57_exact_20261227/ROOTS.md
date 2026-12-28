# What exchanging 14 and 56 costs, and what their product certifies

**PROVED with FINITE-EXACT scalar checks.** For any solution, the Fibonacci exchange on the [level-11 torus](../moore57_eleven_20261227/TORUS.md) cannot be implemented even approximately in rank by slot permutations. At least 453 dimensions on one side and 244 on the other fail the exchange. In the other direction, for candidate **permutations** the two-root equation on eight specified vectors per exterior branch, together with the linear mixed equations, suffices to certify the full graph. Neither result assumes linearity of the matchings as functions of slot labels.

## Three coordinates, two projectors

Use the [exact score](../moore57_energy_20261227/README.md). On the 3,135-dimensional space of contrasts, meaning zero sum on each of the 57 branches, let $X$ denote leaf adjacency. Over $\mathbb F_{71}$ put
$$
 Y=(17X+16I)/15,\qquad U=54X+62I=7I-15Y.
$$
The two eigenvalue triples $(X,Y,U)$ are $(7,9,14)$ and $(-8,-8,56)$. The conjugation $U\mapsto-I-U$ is $Y\mapsto I-Y$ and $X\mapsto-I-X$. These conjugate roots are both in the prime field. No field automorphism of $\mathbb F_{71}$ interchanges them.

On a solution one has
$$
 P_{14}=\frac{U-56I}{14-56}=\frac{X+8I}{15},
 \qquad P_{56}=\frac{U-14I}{56-14}=\frac{7I-X}{15}.
$$
They split the identity. The real projections in the rightmost formulas have ranks 1,672 and 1,463 by trace zero. At 71 each rank can only drop by the minors test, and their sum must stay 3,135. Thus the field ranks are the same. These are full contrast ranks, before imposing the four stars.

### One input per star

For $K=\langle57\rangle$ take the [56 letters](../moore57_energy_20261227/PHASE.md)
$$
 S=\mathbb F_{71}\setminus(K\cup7K\cup21K).
$$
Their sum is zero since the three omitted orbits each have sum zero. On a source branch $i$ place the letters in a fixed bijective order as a contrast $w_i$, zero elsewhere. For each other branch, $15P_{14}w_i$ and $-15P_{56}w_i$ give exactly the same list of letters there. At each leaf the letter names its partner in $i$. Thus even **one** projected vector, with known source, records the entire star. The sign and scale matter. Arbitrary output vectors must pass the permutation and reciprocal consistency tests.

It follows from [the reconstruction theorem](STARS.md) that for every exact score and any four marked branches, over one fifth of the choices of eleven further source branches give projected data that recover the whole solution. Either projection can be used independently at each source. Supplying such data still entails specifying 517 new matching tables. This encoding requires no equivariance of edges under multiplication by 57.

## The two-root exchange has a uniform rank obstruction

Take two genuine labelled solutions, possibly identical, and allow arbitrary permutations of their branches and of the 56 slots within each branch. Transport the second solution to the first labels, giving $X'$ beside $X$. For the proposed exchange the defect is
$$
 U+U'+I=54D,\qquad D=I+X+X'=15(P_{14}+P'_{14}-I).
$$
Here $D$ is also defined over the reals. Its field rank counts the total number of independent failed exchange directions. In detail let $V,W$ be the 14 and 56 spaces, with primes for the other solution. Over either field (using 7 and $-8$ on the real side),
$$
 \ker D=(V\cap W')\oplus(W\cap V').
$$
Indeed if $Pv=(I-P')v$, their common value lies in the first intersection and the remainder in the second. The intersections have equal dimensions, because $W=V^\perp,\ W'=(V')^\perp$ and the two restrictions of the pairing between $V,V'$ are transposes of the same square matrix. The ambient bilinear form is nondegenerate also at 71. Hence the rank is odd, and the excess of failed directions from $V$ over those from $W$ is always 209.

Let $c$ be the number of undirected leaf edges shared in these labels. Write $r$ for the real rank and $q$ for the rank modulo 71. Over the reals $\|D\|\le15$ by the projection formula. In the trace of $XX'$ the full leaf contribution is $2c$, from which we remove $57\cdot56$ on the branch constants. Since both real adjacencies have trace zero and square trace $56\cdot3135$ on contrasts,
$$
 225r\ \ge\ \operatorname{tr}D^2
 =113\cdot3135-2\cdot57\cdot56+4c
 =347871+4c .
$$
In particular $r\ge1547$.

There is an extra arithmetic gain over the norm bound. Work in an integral basis of the branch-sum-zero lattice, for example slot differences to one base slot per branch. The product of the $r$ nonzero real eigenvalues of $D$ is a nonzero integer up to sign, the sum of the principal minors of order $r$. Each minor is divisible by $71^{r-q}$ by row reduction modulo 71 followed by lifting. Also $\dim(V\cap V')\ge209$ over the reals, so at least 209 eigenvalues equal 15. The product is divisible by $15^{209}$, by dividing the integer characteristic polynomial by the monic factors at 0 and 15. These two divisibilities are coprime. We obtain
$$
                     71^{r-q}\le15^{r-209}.
$$
The lower bound on $q$ increases with $r$. Using odd parity gives $q\ge697$. Hence
$$
 \boxed{\dim V-\dim(V\cap W')\ge453,\qquad
        \dim W-\dim(W\cap V')\ge244 .}
$$

### Restriction to the unknown exterior

For two solutions in identical four-star labels $c\ge218\cdot56$ gives $r\ge1765$. We can also improve the arithmetic gain. Over the reals, the 220-dimensional marked contrast space $E$ has $Xv=X'v$ for $v\in E$. Thus the projections of $E$ into the two eigenspaces are shared by the two solutions. Each such projection is injective on $E$, since a marked-only eigenvector at 7 or $-8$ would be an eigenvector of a cubic adjacency at the same eigenvalue, impossible over the reals. Consequently the common negative space has dimension at least 220 and the common positive space has dimension at least $220+209$. The difference 209 follows by taking the orthogonal complement of the sum of the two positive spaces. These common spaces contribute eigenvalues $-15,+15$ of $D$.

We can therefore replace $15^{209}$ in the divisibility argument by $15^{649}$. This gives
$$
 71^{r-q}\le15^{r-649},\qquad q\ge1057,
 \qquad \text{losses at least }633,\ 424 .
$$
This argument takes the shared dimensions over the reals before reducing the integer characteristic polynomial. It does not require the marked projection to stay injective modulo 71.

Now impose zero coordinates on the four marked branches in either eigenspace over $\mathbb F_{71}$. This costs at most 220 dimensions per space. For such vectors $D$ also vanishes on the marked coordinates of the output, since the marked rows agree and $Xv$ is a multiple of $v$. In the [four-star notation](../moore57_six_20261227/PROJECTOR.md) these input vectors on the exterior belong to $\ker N^t$. In particular
$$
 \boxed{\begin{aligned}
 \operatorname{rank}_{71}(D|_{V\cap E^\perp})&\ge413,\\
 \operatorname{rank}_{71}(D|_{W\cap E^\perp})&\ge204 .
 \end{aligned}}
$$
The output spaces are separate because $D$ sends $V$ into $V'$ and $W$ into $W'$ by the projection formula. Thus at least 617 independent failures occur entirely on exterior contrasts.

These bounds apply to crossing the two roots. For [preservation of the same root](SEPARATION.md) the question is different and identical solutions have zero loss.

On eleven letters the two torus dimensions are five and five. The imbalance on the Moore graph already prevents an invertible global exchange. The argument above also prevents confining all the failure to the 209 excess dimensions. A choice of different coordinate permutations on different branches is covered, as is a common permutation powering operation on five-cycles. There is no claim that the Moore equation itself requires such an exchange.

## An exact test using eight inputs per exterior branch

Now start from a **candidate** with reciprocal permutation tables, zero diagonal blocks and the rooted tree. No spectral assumption is needed. Fix an anchor branch and label every other branch by its partners in that branch. Select the same eight labels $B$ on every nonanchor branch. On each such branch separately divide the other 48 labels arbitrarily into eight groups of six. For each group take a vector $v$ with weights
$$
                         1,\ 2,\ 4,\ 8,\ 16,\ 32
$$
on those six leaves, zero elsewhere, then subtract its mean on its branch. Perform the field test
$$
                  (U-14I)(U-56I)v=0 .                                 \tag{1}
$$
This is a vector equation using all output branches.

* For a legal four-star chart check the [linear mixed equations](../moore57_six_20261227/PROJECTOR.md) $LN+ND+N=J$ in that note's block notation. Use an anchor from the four and apply (1) to **only the 53 exterior branches**, a total of 424 input contrasts.
* Without any prior equations, use (1) on the 56 nonanchor branches and test just **two** such groups at the anchor, chosen to include all eight labels in $B$ between them. This gives 450 inputs in total.

**Either test is equivalent to the full Moore condition** on its stated domain. Testing the two projectors for idempotence on the same inputs would duplicate the same equation. Exact score for binary tables additionally requires the Moore equation, since even incorrect permutation tables have squared entry sum 154336.

### From a field equation to six exact columns

For the full candidate adjacency $A$ on 3,250 vertices put
$$
 R=A^2+A-56I-J .
$$
Its diagonal, tree rows and within-branch blocks are zero by the matching rules. Between different leaf branches $i,j$ its block is $C-J_{56}$, where $C$ counts the direct route and the 55 two-step routes through other branches. This is a sum of 56 permutation matrices, so every row and column sums to 56. Consequently $R$ kills branch constants. On contrasts the left side of (1) is $54^2 Rv$ modulo 71, by polynomial expansion and extension by zero to the tree.

Fix one output branch different from the input branch. Each row of $C$ now has a nonnegative **integer** weighted sum congruent to 63 modulo 71. The average over these 56 rows is exactly 63 by the column totals. Hence every sum is 63. This step is essential. Six hits with multiplicities $(0,1,1,0,0,4)$ would have sum 134 and pass the congruence by themselves.

The binary expansion of 63 has six ones. A sum of powers of two giving 63 requires at least six terms, with equality only for the six distinct powers displayed above, since every carry reduces the number of terms. The average number of hits is exactly six by the column totals. Thus each row hits all six positions exactly once. This proves that the six columns of $R$ vanish over the integers, and by symmetry their rows do too.

### Why the untested rows cannot hide a defect

The following argument works for any simple $d$-regular graph of order $d^2+1$ with $R=A^2+A-(d-1)I-J$. Let $T$ consist of the vertices with nonzero rows of $R$. Call the other vertices good. If $T$ is nonempty and the maximum degree induced by $T$ is $h$, then
$$
                            h^2\ge 2(d-h).                             \tag{2}
$$
Indeed a row $i$ in $T$ sums to zero and has a negative entry at some $y$, necessarily $-1$. For every good neighbor $c$ of $y$ we have $(RA)_{ic}=(AR)_{ic}=0$, by regularity and the zero column at $c$. Hence $c$ is adjacent to some $z$ with $R_{iz}>0$. Two different such $c$ cannot use the same $z$, since two common neighbors of $y,z$ would make a four-cycle through good vertices. Every vertex of a triangle or four-cycle has a positive entry in its own row. There are therefore at least $d-h$ distinct positive positions. Each requires at least two direct or two-step routes from $i$. All these routes lie in $T$ because together they form triangles or four-cycles. There are at most $h+h(h-1)=h^2$ such routes. This proves (2).

In our test, every nonanchor vertex still in $T$ has its label in $B$. Each of the eight anchor slots in $B$ has zero error row, either from the mixed equations and chart or from the two anchor inputs. Thus for a nonanchor vertex of label in $B$ there is exactly one direct or two-step route to each of these eight slots. The direct route uses its own label, so it has exactly seven nonanchor neighbors with labels in $B$. Its anchor neighbor is good. Any remaining suspect anchor vertex has label outside $B$ and all its neighbors are good. Therefore $h\le7$, contradicting (2) for $d=57$.

The argument even allows a common omitted set of ten labels if the corresponding anchor columns are checked, since $9^2<2(57-9)$. Eight is convenient for groups of six. The weighted tests alone do not certify an arbitrary field matrix with entries of mixed sign.

**Reproduction.** Run `python3 -B check_roots.py | diff -u check_roots.out -`. The [output](check_roots.out) checks the transformations at all 71 scalars, the six-hit boundary, the integer rank comparisons and (2) on all anchored matching systems in degrees 2 through 4. The proof for 57 is uniform.
