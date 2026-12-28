# Recovering four erased branches from the missing routes alone

**PROVED.** Start with any system of reciprocal permutation tables on **53 labelled branches of 56 slots**. There is a polynomial test for whether it extends to a rooted degree-57 Moore graph. It uses only short routes and sets of slots. If it extends, the four missing branches and all 218 missing tables are unique up to naming the erased branches and their slots.

More precisely, take only the leaves and their indicated matching edges. Require girth at least five. Join two leaves in **different** branches in a new graph $M$ if there is no direct or two-step route between them. The exact remaining condition is this.

> The edges of $M$ partition into 224 cliques of size 53, arranged in four classes each partitioning the 2,968 leaves.

There is no free choice of a four-branch chart, no separate test for a cubic square root, and no mixed equation left to solve after this condition holds. If a specific chart was prescribed, compare it with the recovered one in the prescribed labels. The [two possible roots for the same pair lists](../moore57_six_20261227/ROOTS.md) do not have the same complete exterior with those labels.

The proof also works for $r\ge2$ erased branches at degree $d=q+1$, with $q$ leaves per branch and $h=d-r$ retained branches, provided
$$
                              q>r^2(r-1).
$$
This includes $(d,r)=(7,2)$. The argument below uses the general letters, with the numerical values $q=56$, $h=53$, $r=4$ for the main case.

## Why the clique test is executable

Necessity follows by taking the $h$ retained neighbors of each erased leaf. The unique midpoint property gives every missing pair exactly once. Each class partitions the leaves by the matching to one erased branch.

In any proposed decomposition each clique contains one slot per retained branch. Two cliques meet at most once. Each leaf belongs to $r$ cliques. Two adjacent vertices $x,y$ in $M$ have a common clique $K$. At most $(r-1)^2$ common neighbors lie outside $K$, since they must meet another clique at $x$ and another at $y$. Consider the subgraph of $M$ on the common neighbors.

* Each vertex of $K$ other than $x,y$ has degree at least $h-3$ there.
* An outside vertex meets at most $r$ vertices of $K$, including $x,y$. Its degree is at most $(r-1)^2-1+r-2$ there.

At degree 57 this separates **50 from 10**. In general the strict gap follows from the hypothesis. Thus every edge determines its clique, and one can check the resulting sets for the required size, completeness and edge partition. No enumeration of 53-subsets is needed.

In the graph on cliques joining disjoint ones, two members of the same class have at least $q-2$ common neighbors. A clique is disjoint from just $q-h=r-1$ cliques in any other class. Thus two members of different classes have at most $r(r-1)$ common neighbors, fewer than $q-2$. This separates **54 from 12**. The classes are forced too. Check that they are actual partitions. These recognition arguments prove uniqueness conditional on a valid decomposition. It remains to show that the test suffices.

## From the exterior equation to a real internal matrix

Let $L$ be retained leaf adjacency and $N$ the retained-leaf by clique incidence matrix. Every block of $N$ is a permutation matrix. Put $P_s=I_s\otimes J_q$ with all-one blocks. Counting direct and two-step routes yields
$$
               L^2+L+NN^t=qI+J-P_h .                                \tag{1}
$$
For the diagonal count, $h-1+r=q$. Between different retained branches girth gives at most one route and $NN^t$ fills exactly the missing pairs.

For the moment restrict all maps to real vectors with zero sum on each branch. On the $r$ erased branches
$$
                    K=N^tN=hI-H
$$
where $H$ connects disjoint cliques from different classes. Indeed each off-diagonal block before restricting is $J_q-H_{ij}$. The degree of $H$ is $(r-1)^2$. Hence $K\ge gI$ with
$$
                      g=h-(r-1)^2=q-r(r-1)>0 .
$$
In particular $N$ is injective on these contrasts. By (1), $L$ commutes with $NN^t$ and preserves the image of $N$. Write $LN=NT$. Commutation gives $TK=KT$, while symmetry gives $KT=T^tK$. Thus $T$ is symmetric. Set $D=-I-T$. Applying (1) to $N$ and cancelling $N$ gives
$$
                    D^2+D=qI-K .
$$
Extend $D$ by $J_r-I_r$ on branch constants. Checking that summand separately gives the full identities
$$
              ND=J-N-LN=:A,\qquad D^2+D+N^tN=qI+J-P_r.               \tag{2}
$$
This reverses the [usual block reduction](../moore57_six_20261227/PROJECTOR.md). We know $L$ and have inferred a **real** $D$ without prescribing its entries.

## The real solution is forced to be binary

First $A$ in (2) is binary. For a clique column, a retained vertex cannot meet two clique members by adjacency, as they would then share a retained midpoint. A clique member cannot meet another directly either. Consequently $N+LN$ is binary.

Take a column $t$ of $D$, with $a=Nt$ a binary column of $A$. Its sum on its own branch is zero and on each other branch one. Let $s_i$ be that sum on the branch of coordinate $i$. Reading the full Gram identity at $i$ gives
$$
        0\le (N^ta)_i=h t_i+(r-1)-s_i-\sum_{j\sim_H i} t_j .
$$
At a negative minimum $-\alpha$ this implies $0\le-g\alpha+(r-1)$. Hence **all entries** satisfy
$$
             t_i\ge-\alpha_0,\qquad \alpha_0=(r-1)/g=3/44
             \quad\text{in the degree-57 case}.
$$
The hypothesis on $q$ gives $(r-1)\alpha_0<1/r$.

Every row of $a$ equal to one contains a coefficient $t_i\ge1/r$. Every row through such a coefficient is positive by the negative bound, hence is exactly one. Call these coefficients large. Each large coefficient has a stronger lower bound. Averaging all $h$ rows through it, or using the same Gram identity with $(N^ta)_i=h$, gives
$$
       h t_i\ge h-(r-1)-(r-1)^2\alpha_0=h(1-\alpha_0).
$$
Two large coefficients cannot occur in one row, since its sum would be at least $2-r\alpha_0>1$. Therefore $a$ is the disjoint sum of the $N$-columns of the large coefficients.

There are exactly $r-1$ of these, since $a$ has $r-1$ ones per retained branch by (2). Let $b$ be their indicator. Then $N(t-b)=0$, so $t-b$ is constant on each erased branch, by injectivity on contrasts. We still have to rule out a wrong number of large coefficients on some branch. If there are $k_j$ large coefficients on branch $j$ with prescribed sum $s(j)$, the constant difference there is $(s(j)-k_j)/q$. This does not by itself force zero. The following incidence observation fixes the branch names.

Write $i$ for the column's own coordinate and $c$ for its class. The supports of $a$ and column $i$ of $N$ are disjoint because $A=J-N-LN$. Thus $b_i=0$ and $D_{ii}=-k_c/q\le0$, where $k_c$ denotes the large-coefficient **count** for class $c$. But the diagonal equation in (2) and the branch constants give
$$
 D_{ii}=r-1-\|t\|^2
       =\frac{\sum_j k_j^2-(r-1)}{q}\ \ge0 ,
$$
since the integer class counts sum to $r-1$. Equality forces $k_c=0$ and every other count to be one. Thus $t=b$. This recovers the branch information lost in passing from $D$ to $ND$.

It follows that $D$ is a symmetric binary matrix with zero within-branch blocks and permutation off-diagonal blocks. Together (1) and (2) are exactly the full leaf equation. Attach the parents and the root to obtain a Moore graph. In fact the large coefficients of $t$ are precisely those $N$-columns wholly contained in the support of $a$. For any other column, meeting each of $r-1$ selected columns in at most one slot cannot cover its $h$ slots. Thus every recovered edge can be read by set containment without inverting a real matrix.

## Consequences for the chart search

For an already specified legal $N$, the exterior quadratic alone implies completion with **some** internal matching system. The recovered $D$ is unique for $(L,N)$, so if a prescribed internal root differs, that particular chart fails. When the six missing-pair lists admit only one internal root, the linear mixed equations are redundant at a complete exterior solution. This does not make those equations redundant during partial search.

The threshold $3/44$ comes from the same Neumann-series estimate as a contraction. On contrasts $K^{-1}=h^{-1}\sum_{\ell\ge0}(H/h)^\ell$ with ratio at most $9/53$. This contraction is real. The gap to $1/4$ forces integral choices before one uses the [finite-field exchanges](EXCHANGE.md).

**Reproduction.** Call `exterior.extend(57, 4, tables)` with all 1,378 permutations on the retained branches numbered 0 through 52. It returns the unique completed tables in newly assigned labels, or `None`. Run `python3 -B check_exterior.py | diff -u check_exterior.out -`. The [controls](check_exterior.out) recover the two erased branches in all 1,050 choices for the Hoffman–Singleton graph, checking the recovered partitions against the actual ones, and reject a one-transposition change for each choice. The 57 case is proved by the inequalities and block identities, with no claim to have enumerated the exteriors.
