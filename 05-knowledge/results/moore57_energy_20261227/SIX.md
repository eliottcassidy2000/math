# Which six-vertex tournament labels can a matching preserve?

**PROVED with FINITE-EXACT tables.** There are 56 unlabelled tournaments on six vertices. Among those classes, **45** have a carry realizable by a tournament on six vertices and **11** have a carry impossible at every order. In a degree-57 Moore completion, label the leaves in each branch bijectively by these 56 classes, independently. At least **24,738** of the 89,376 leaf edges must cross this 45 versus 11 split. At least **74,924** must change the full packing polynomial. These are restrictions on every binary solution, with no assumption that an arithmetic labeling is canonical.

## A finite test suggested by the supplied paper

In *Factoring Integer Polynomials by Random Projections* (Xuda Ye and Zhihan Zhang, supplied `2612.07225v1.pdf`, Section 2.5, Lemma 2.6), equality of coordinate readings on a vector space groups indices. Containment of all block indicators gives refinement. A separate exact product test certifies the grouping. The distinction matters here. The grouping step has a direct tournament version, while a polynomial factor need not come from a physical strong component. The results below use only direct counts.

For a finite list of tournaments, take as rows the coefficient functions of $Z$ from [the carry theorem](CARRY.md), or a smaller list of evaluations. Equal columns in the full list mean equal packing polynomials. If the evaluations are functions of the coefficients, their groups can merge true polynomial classes. Test the grouping by comparing the **full coefficients** inside each group. For physical realization of an ordinal product, exhibit a tournament for each factor and multiply its packing polynomial exactly. Conversely decomposing a tournament into strong components gives such a product. No uniqueness of the component list is required. For example two cyclic triangles in ordinal sum already give $(1+z)^2$.

Use the [level-11 quotient](../moore57_eleven_20261227/TORUS.md#the-resulting-quotient-is-exactly-the-next-fibonacci-factor) to add the reading
$$
               \rho(Z)=Z(56)\bmod71,\qquad 56^2+56+3=0\bmod71.
$$
For $Z=1+c_1z+c_2z^2$ one recovers
$$
 c_2=\frac{\rho(Z)-1-56(H-1)/2}{56(56-2)}\pmod{71},
 \qquad c_1=(H-1)/2-2c_2 ,
$$
where $H=Z(2)$ is kept as an integer. On six vertices $c_2\le10$ by counting unordered partitions into triples. Hence this recovers $Z$ exactly. The scalar $H$ alone has 19 values for 27 polynomials. The ambiguity already at height nine is $(1+z)^2$ versus $1+4z$.

The two readings still separate all **377** distinct product polynomials of two six-vertex classes. For three classes the conclusion fails even for predicting the carried reading. Pad the first product by a transitive six-vertex factor.
$$
\begin{aligned}
 P&=(1+12z+2z^2)(1+16z+z^2),\\
 Q&=(1+z)(1+5z)(1+14z+2z^2).
\end{aligned}
$$
Both give $(H,\rho)=(1221,40)$. Yet $\rho(\mathcal R P)=16$ and $\rho(\mathcal R Q)=13$. In every degree
$$
 56\,\rho(\mathcal R Z)=\rho(Z)-1+56(1-\lceil c_1/2\rceil)\pmod{71}.
$$
Thus at fixed $\rho$ the exact extra datum for the carried reading is $\lceil c_1/2\rceil\bmod71$. This does not certify a physical realization on its own.

## The 11 failures and the converse operation

The [table](check_six.out) enumerates all $2^{15}$ labeled orientations modulo all 720 permutations. A set bit in lexicographic pair order, starting at the low bit, means the smaller vertex beats the larger. The coefficient $c_1$ counts directed triangles and directed five-cycles up to rotation, and $c_2$ counts pairs of complementary cyclic triples. These exhaust all packings. The table gives an orientation for each input polynomial and each accessible output. There are 35 strongly connected classes, 21 others, and 12 fixed by reversing every arc. The 35 strong classes include nine fixed ones. Thus even though the [Fibonacci square at 71](../moore57_projection_20261227/ENERGY.md) has order 35, no transitive cycle on the strong classes can commute with converse. It would have to preserve the nine fixed points.

Every carry here is $1+az$ with $a=\lfloor(H-1)/4\rfloor$. Only two outputs lack six-vertex realizations.

| Input heights | Number of classes | Formal output | Output height |
|---|---:|---|---:|
| 13, 15 | 2 + 6 | $1+3z$ | 7 |
| 41, 43 | 1 + 2 | $1+10z$ | 21 |

[THM-1370, the all-order exclusions](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) rules out both. The two input square gaps are $8\cdot7$ and $8\cdot21$ since $(2h+1)^2-(2h-1)^2=8h$. The arrows $7\mapsto21$ and $1+3z\mapsto(1+3z)(1+z)$ commute with evaluation at two. The latter target differs from $1+10z$ by $3z(z-2)$. This discrepancy is visible at 56.

## Integer mixing in any exact graph

Let $A$ denote leaf adjacency, $J$ the all-ones matrix and $J_b$ the all-ones blocks on the branch diagonal, zero elsewhere. Take any feature of the labels with part sizes $a_1,\ldots,a_r$ in each branch. For one part of size $a$ per branch put $p=57a$, let $u$ be its indicator, $x=Au$ and let $e$ count internal undirected edges. The equation
$$
 A^2+A=56I+J-J_b
$$
gives $\sum x=56p$, $u^tx=2e$ and $\sum x^2=p(56+56a)-2e$. If $t=qn+r$ with $0\le r<n$, the minimum square sum on $n$ integers summing to $t$ is $B(n,t)=nq^2+(2q+1)r$, by pairwise balancing. Thus
$$
 B(p,2e)+B(3192-p,56p-2e)\le p(56+56a)-2e .
$$
Let $L(a)$ be the largest integer $0\le e\le28p$ passing this inequality, and $L(56)=89376$. At least $89376-\sum_i L(a_i)$ edges cross the feature partition. These integer bounds require no randomness.

There is also an exact count in a common choice of coordinates. Pick one branch and propagate its labels to all others by the matching edges from it. Every leaf off the chosen branch now sees every other label once in the 55 remaining branches. Indeed its 56 routes to the chosen branch exhaust all slots and the direct edge already uses its own label. Thus **exactly** $28(56^2-\sum_i a_i^2)$ edges change feature. This extends the [stripe calculation](../moore_zeckendorf_color_cuts_20261203/README.md) to a comparison with arbitrary labelings.

| Preserved feature | Minimum violations proved for arbitrary labels | Exact violations under propagation |
|---|---:|---:|
| Carry is physical | 24,738 | 27,720 |
| Fixed by converse | 26,388 | 29,568 |
| Packing polynomial | 74,924 | 83,552 |
| [29-bit orbit or neutral set](BOUNDARY.md) | 73,000 | 81,536 |
| Ferrers classes of sizes 21, 13, 22 | 50,993 | 57,176 |

For example even allowing each pair of branches its own bijection **commuting with converse** cannot beat the second bound. Every such bijection must carry fixed classes to fixed classes. Even allowing a separate permutation of polynomial classes that preserves their sizes forces at least 57,352 errors by grouping the classes by multiplicity. For any four selected branches the 218 prescribed tables cover at most $218\cdot56=12208$ edges. Hence at least **62,716** of the exterior leaf edges must change $Z$, whatever the prescribed tables do.

The sign and the orientation of a tournament were used only in computing its cycles, connectivity and converse. A leaf matching is a bijection between classes. No orientation of tied classes is needed. A graph is free to change all these features, which is why the bounds do not exclude the binary score.

Run `python3 -B check_six.py` to reproduce [the census, products, examples and all integer inequalities](check_six.out).
