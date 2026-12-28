# Local exchange of 14 and 56 on a tree of determinant −71

**PROVED.** A product of two swaps tests one matching. A product of seven swaps can force an exchange specific to characteristic 71. Two such products with a common six-vertex path isolate the error on a pair of exterior branches. Together these tests suffice for arbitrary nonlinear permutations. This coexists with the [global exchange obstruction](../moore57_exact_20261227/ROOTS.md).

## Which directions can a permutation exchange?

Work on the space of contrasts, of sum zero on each leaf branch over $\mathbb F_{71}$. Assume reciprocal permutation tables. Let $X$ be leaf adjacency restricted to contrasts. Do not yet assume the Moore quadratic. In the [three coordinates](../moore57_exact_20261227/ROOTS.md) put
$$
 Y=(17X+16I)/15,\quad U=7I-15Y,\quad B=2X+I,\quad
 P=(I+B/15)/2,\quad Q=(I-B/15)/2 .
$$
The desired eigenvalue triples $(X,Y,U)$ are $(7,9,14)$ and $(-8,-8,56)$. Thus $B$ acts by $15,-15$. The operators $P,Q$ are complementary projections exactly when $B^2=225I$.

Let $T$ simultaneously swap disjoint pairs within branches. For each pair take $d_i=e_{a_i}-e_{b_i}$ and let $D$ have these columns. The negative space of $T$ has projection $DD^t/2$. Form the compression
$$
              C=\tfrac12 D^t B D=I+D^t X D .
$$
Off-diagonal entries are $0,\pm1,\pm2$. Their magnitudes count matching edges between the two pairs. Entries between different pairs in one branch vanish.

For $w=Du$ the following are equivalent.

* $Cu=0$ and $(B^2-225I)w=0$.
* $v=Pw$ belongs to the 14-space of $U$, $Tv=-Qw$ belongs to the 56-space and $v-Tv=w$.

Indeed $Tw=-w$ and $Cu=0$ is exactly $T(Bw)=Bw$. Thus $TPw=-Qw$, and the quadratic on $w$ gives the two eigenvalue conditions. Conversely any exchange $v,Tv$ gives $w=v-Tv$ in the negative space with $Bw=15(v+Tv)$ and the quadratic on $w$. Hence $Pw=v$. Nonzero $w$ gives two nonzero eigenvectors. On an exact graph the exchange dimension for this $T$ is precisely the nullity of $C$. A singular compression alone gives only the first half of the test on a candidate.

For two swaps on different branches, $\det C=1-a^2$ with $a$ the signed contact count. The exchange dimension is one exactly for one contact. For a source pair $A$ and target pair $H$ the answer is therefore $|M_{ij}(A)\cap H|\bmod2$ where $M_{ij}$ sends slots of $i$ to slots of $j$. Tests on the 55 target pairs $\{0,t\}$ determine the image pair up to complement, and its required size two fixes the choice. Intersecting images of two source pairs meeting at one slot recovers its image. This applies to each of the [272 determining tables](../moore57_exact_20261227/COUNT.md). It interprets data, without supplying missing answers. The two-swap test already works over the reals.

## The first characteristic-71 tree

If the graph of nonzero off-diagonal entries of $C$ is a forest, every permutation term consists of fixed points and disjoint transpositions. Consequently
$$
           \det C=\sum_{M\ {\rm matching}}(-1)^{|M|}
                           \prod_{ij\in M} C_{ij}^2 .
$$
Swapping the order of pair endpoints recursively from each root removes the signs. Among forests on at most seven vertices with edge magnitudes one or two, a nonzero integer determinant divisible by 71 first occurs on the **$E_7$ tree** with all six magnitudes two. The [finite check](check_exchange.py) enumerates rooted trees by multisets of children, forgets the root, then tries all magnitudes. Disconnected determinants factor.

Take center 0 and arms $(1),(2,3),(4,5,6)$. With positive signs,
$$
 C=I+2A_{E_7},\qquad u=(21,-42,14,-28,-18,-12,24)^t,\qquad Cu=-71e_0 .
$$
The center cofactor is the product $1\cdot(-3)\cdot(-7)=21$ of the three path determinants. Thus $\det C=-71$ and the nullity modulo 71 is one. The matching expansion gives $1-6\cdot4+9\cdot16-3\cdot64=-71$. With short-arm magnitude $a$ instead, the determinant becomes $13-21a^2$. For $a=0,1,2$ it is $13,-8,-71$. The last case distinguishes the double contact that the two-swap question alone could not separate from zero.

There are exactly three ways up to reversal to attach a new leaf to $P_6$. Put $f_n=\det(I+2A(P_n))$, so $f_0=f_1=1$ and $f_n=f_{n-1}-4f_{n-2}$. Attachment at position $i$ has determinant $f_6-4f_{i-1}f_{6-i}$. The three cofactors are $33,5,21$ and the determinants are $-119,-7,-71$. Thus exactly the central attachment selects 71. The [other forest convention](FOREST.md) gives $21=\det(I+L(P_4))$ and $4\cdot13=\det(I+L(Y_5))$ for the same two integers in $13-4\cdot21$. This last agreement compares different matrices. The exchange proof uses the adjacency recurrence.

## Two copies sharing the path compare two exterior branches

Assume now the six known pair projections of a legal chart and the linear mixed equations $LN+ND+N=J$ in [block notation](../moore57_six_20261227/PROJECTOR.md), where that note uses $D$ for the marked adjacency. This ensures exactly one direct or two-step route whenever one endpoint is in a marked branch and the other in a different branch. In particular a marked leaf and a different leaf have at most one common neighbor among the leaves, also when in the same branch by the matching rule.

Fix an ordered pair of leaves at one marked branch as center. In each exterior branch $j$ let $d_j$ now denote its transported difference, by the known table. Fix any two different exterior branches $j,k$. There is a **common path** on vertices $3,2,0,4,5,6$ of the tree such that either transported pair in $j$ or $k$ can be added as vertex 1. All consecutive pairs are matched in order on both slots and there are no other contacts within either tree.

Use two other distinct marked branches for vertices 3 and 5. Vertices 2,4,6 will be placed in distinct exterior branches outside $j,k$. Always transport both slots along the tree edge in order. The two possible short arms need never be tested for contact with one another.

* For vertex 2 choose an exterior branch and continue to the fixed marked branch for 3. Contact of 2 with either short arm excludes at most four choices per arm. Each of the two center slots can have at most one common neighbor with each of the two given slots. As the branch varies, each slot arriving at 3 is injective in the choice, by distinct two-step routes between marked branches. Avoiding contact of 3 with the center and both short arms costs at most four per pair. At least $53-2-8-12=31$ choices remain.
* For 4 and 5 do the same, avoiding 2 and 3 as well. At least $53-3-16-20=14$ choices remain.
* For 6 transport from 5, which is marked. Avoid contacts with the center, 2, 3, 4 and both short arms. At least $53-4-24=25$ choices remain.

The count uses only the mixed equations and known projections. It does not assume the remaining exterior quadratic. Finding a path for a given candidate may use that candidate's proposed exterior edges.

## An exact criterion

On the full leaf space set
$$
 R=X_{\rm leaf}^2+X_{\rm leaf}-56I-J+I_{57}\otimes J_{56}.
$$
It vanishes on branch constants, on the diagonal blocks and on all rows incident to a marked branch. On contrasts $4R=B^2-225I$. Take a fixed exterior reference branch $k$ and the 55 center differences to a fixed base slot. For each such difference and every exterior $j\ne k$ choose any common path above. Require that **both** seven-swap exchanges hold on their displayed $u$ vectors, including the eigenvalue condition.

Then $R$ kills both tree vectors. Subtraction leaves just $-42(d_j-d_k)$, so $Rd_j=Rd_k$. Therefore all 53 images agree. Their common value vanishes in every exterior branch by the zero diagonal blocks and in the marked branches by the mixed equations. The transported differences are bases of the exterior contrasts. Hence $R=0$ modulo 71. The integer route counts lie between 0 and 56, so each is exactly one. This gives a Moore graph. The converse holds by the compression argument, for **every** such common path.

Thus 2,860 pairs of genuine local exchanges suffice, without requiring one global exchange. This criterion separates the combinatorial part of the switch from its spectral part. The permutation of slots exchanges two particular vectors. It need not preserve graph adjacency.

**Reproduction.** Run `python3 -B check_exchange.py | diff -u check_exchange.out -`. The [output](check_exchange.out) covers the tree enumeration, the kernel, contact decoder and counting inequalities. The route argument is a proof for all candidate charts satisfying the stated mixed hypotheses.

## A two-swap version without mixed assumptions

For comparison there is an exact variant that works even before the mixed equations are imposed. Choose one anchor and use its tables to give the same labels $0$ through $55$ to each branch. Set $d_{i,t}=e_{i,0}-e_{i,t}$ for $1\le t\le55$. Choose any derangement $\pi$ of those 55 nonzero labels. A choice respecting the [eleven five-cycles](../moore57_energy_20261227/PHASE.md) is to use the cited alphabet and let $\pi(t)=57t$ modulo 71. This is a coordinate choice on the anchor, with no equivariance demanded of any other table.

For each nonanchor branch $j$ and each $t$ take the two swaps on the indicated pairs, with the anchor indexed by $a$. The two pairs share exactly one matching contact, at zero. The compression has all four entries one. Thus the candidate for an exchange is
$$
                  w=d_{a,t}-d_{j,\pi(t)} .
$$
An actual exchange on this input is equivalent to $Rd_{a,t}=Rd_{j,\pi(t)}$. For a fixed $t$ require it for every $j$. This common output vanishes on the anchor because $R_{aa}=0$ and on every other branch because $R_{jj}=0$. As $t$ varies the inputs on every branch are bases. Thus $R=0$ as before. The 3,080 specified exchanges suffice on every reciprocal permutation assignment, with a single anchor. This version works in characteristic zero as well. The seven-swap version uses a determinant which is nonzero over the reals.
