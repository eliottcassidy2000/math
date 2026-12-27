# What one more exterior star would cost

**PROVED.** Fix any four-star chart at degree 57. There is a necessary joint condition on its 53 classes of rows. It uses all four coordinates at once and counts supply across 56 different leaves. In the [explicit chart](SIX.md), it rules out the displayed example with six alternating groups. This test does not rule out arbitrary regroupings.

## Exact requirements

For each selected branch $i$ assign arbitrary values $f_i$ to its slots in an abelian group. Write $F(y)$ for the four values at the contacts $x_i(y)$ of an exterior leaf $y$. Denote the matching from selected branch $j$ into $i$ by $M_{ji}$. For each $y$ in an exterior class $t$ a completion must choose one neighbor $y_s$ in each other exterior class $s$, satisfying simultaneously
$$
 \sum_{s\ne t} F_i(y_s)
 =\sum_{x\in i} f_i(x)-f_i(x_i(y))
    -\sum_{j\ne i}f_i(M_{ji}x_j(y)). \tag{1}
$$
Indeed the 56 targets on branch $i$ are reached once each. One is reached directly and three via the other selected branches. The other 52 use the **same** neighbors $y_s$ for every coordinate.

A general integer test assigns prices $p_s(v)$ to exterior leaves in each $s\ne t$. For each $y$ minimize the cost of a choice satisfying (1), treating an empty set as impossible. The sum of these minima over all 56 leaves must be at most $\sum_{s\ne t}\sum_{v\in s}p_s(v)$ since each neighbor in $s$ is used exactly once. Prices may be signed. One can also forbid choices repeating any target. Taking the $f_i$ to be separate formal basis vectors retains the exact missing-slot lists. This uses the idea of assigning distinct slots and charging shared capacity in Batzoglou, *The bilayer theorem for simple cubic bipole packings*, Lemma 4.1 and Proposition 6.1. No lattice packing bound is assumed on the graph.

Changing to a Fibonacci coordinate modulo 71 gives an invariance check. With phase $25^j$ on column $i$ multiply both sides of its equation by that phase. One may also use invertible linear combinations of the four equations, including replacing a pair $(a,b)$ by $(b,a+b)$. The admissible joint choices stay exactly the same provided all coefficients are transported too. A variable phase inside a branch is a fresh feature $f_i$ and has to be reevaluated on the three omitted slots. The following obstruction uses the intrinsic order-seven quotient.

## Four contacts, three differences

In the explicit construction let $\lambda(az+b)$ be the exponent of $a$ to base $w$ in $\mathbb F_8^\times$, reduced modulo 7. The six direct matchings leave this label invariant. Use $f_i=\lambda$ on every branch. Their totals vanish and the four subtracted terms on the right of (1) sum to the same quantity in every coordinate. Take the last three entries minus the first. Put
$$
 Q(y)=(F_1(y)-F_0(y), F_2(y)-F_0(y), F_3(y)-F_0(y)).
$$
Thus $\sum_{s\ne t} Q(y_s)=0$. In the original chart $Q$ is constant in each class, say $q_s$, since $\lambda(hz_i)-\lambda(h)=\lambda(z_i)$. Their sum is zero by the three star projections, whose omitted routes are translations of slope one. After switching, the quadruples still carry their original $Q$.

A switch of order eight leaves $Q$ unchanged, since the only subgroup of order eight is the translation subgroup (its image in a group of order seven is trivial). Swapping two entire branches is just renaming. For each order-seven switch on classes $i,j$, use this renaming if necessary to exchange $m_e\le28$ slots in each direction. The size $m_e$ is a multiple of seven. There are 12 possible class pairs of order seven in the original chart. Every disjoint subset of them is contained in one of eight maximal choices of nine pairs. Enlarge to such a choice using zero exchanges on the added pairs. A class for which only the order-eight switch was used retains its original $q_s$.

## Pricing simultaneous demands

Fix a maximal choice of disjoint pairs. For $e=(i,j)$ put $v_e=q_i-q_j$. For each leaf $y$ of class $t$ the change in the contributions of the available classes of pair $e$ is $\epsilon_e(y)v_e$, $\epsilon_e(y)\in\{-1,0,1\}$. A changed neighbor in $j$ contributes $+1$, one in $i$ contributes $-1$. There is no neighbor in $t$ itself. Thus
$$
 \sum_e\epsilon_e(y)v_e=q_t,\qquad
 \sum_{y\in t}\epsilon_e(y)=m_e(\mathbf1_{t=i}-\mathbf1_{t=j}).
$$
The sum of absolute values in class $t$ is at most $2m_e$ if $t\notin e$, exactly $m_e$ if $t\in e$. The two directions both consume capacity.

For example in maximal choice 0, the first in lexicographic order and the one used in [the construction](SIX.md), class 10 outside the pairs has 58 possible words. Price them by $a\cdot|\epsilon|+d\cdot\epsilon$ with
$$
 a=(18,6,0,18,6,0,12,0,12),\quad d=(3,-1,2,1,-1,-5,5,3,2).
$$
Each costs at least 37, so the total is at least 2,072. When every $m_e\le14$ the available total is at most $28\sum a_e=2016$. For the displayed $m_e=7$ example the upper bound is just 1,008. All 343 possible right sides are representable as individual words in each maximal choice. The shared supply matters.

The [linear checker](check_prices.py) gives prices for all eight choices. The additional [single-coordinate inequalities](prices.txt) have the form $a|\epsilon_k|-d\cdot\epsilon\ge b$ on class $t$, with $d$ chosen so that its signed contribution sums to zero. If $t$ belongs to pair $k$, use the corresponding one-sided words and $d_k=0$. Otherwise use $t$ outside all pairs. This requires $a m_k\ge56b$ or $2a m_k\ge56b$ respectively. Five choices force a size above 28 and are impossible without any small-switch assumption. The remaining choices 0, 3 and 6 are cyclically equivalent. Indeed $\pi$ on classes acts on quadruples by cyclically permuting their last three coordinates and applying $\phi^2$ to every entry, also preserving the matching rules. Run `python3 -B check_prices.py` for [the output](check_prices.out).

## Charging the second moments across all 53 classes

**PROVED with a finite integer certificate.** In every surviving disjoint switch pattern a completion requires
$$
 \sum_e m_e/7 \ge 28 .
$$
Thus at least **392 quadruple locations** must change by order-seven exchanges even after renaming the two classes of each pair to minimize the changes. The chosen construction only changes 126. This lower bound is necessary. Attainment remains open.

Let $L$ be the adjacency on exterior leaves of a completion and $N$ their incidence to the four selected branches. Put $d_e(y)=-1$ on the changed leaves of $i$, $+1$ on those of $j$, zero elsewhere. Then $\epsilon_e=L d_e$. Moreover $N^td_e=0$ because a legal exchange hits the same contacts in each coordinate. With $P$ the matrix of membership in the same exterior class, including the diagonal, the Moore identity gives
$$
 L^2+L=56I+J-P-NN^t.
$$
The parent vertices contribute $P$. The vectors $d_e$ have total zero, mutually disjoint class supports, squared norms $2m_e$, and class totals $-m_e,m_e$. Therefore over the **integers**
$$
 \sum_y(\epsilon_e(y)+d_e(y))\epsilon_f(y)
   =\mathbf1_{e=f}\,2m_e(56-m_e). \tag{2}
$$
This is a common constraint even on the off-diagonal products. Six independent pair tests would not impose it.

Here is the full certificate format for choice 0. The [integer weights](gram.txt) have first line $A$ of length 53, next 53 lines $B$ of width nine, next nine lines $C$ of width nine, and last two lines $D,F$ of length nine. For each allowed word in class $t$ and each possible local change vector $d$ require
$$
 A_t+B_t\cdot\epsilon+(\epsilon+d)^t C\epsilon+D\cdot|d|\le0 .
$$
Outside the class pairs $d=0$. On an endpoint allow either zero or the corresponding signed unit vector. For each pair $e=(i,j)$ and $m=7r,\ 0\le r\le4$, require
$$
 56F_e+m(B_{je}-B_{ie})-2m(56-m)C_{ee}-2mD_e\le56\cdot10000\,r .
$$
Sum the first inequalities over the actual leaves and the second over the actual sizes. Equation (2), the class totals of $\epsilon$ and $\sum_y |d_e(y)|=2m_e$ cancel all terms except
$$
 271205=\sum_t A_t+\sum_e F_e\le10000\sum_e m_e/7 .
$$
Rounding proves the claim. A linear program found the weights. Its search used a distribution on words for each class and a distribution on the five allowed sizes for each pair, imposing those moment equations and minimizing total coset count. The [standalone checker](check_gram.py) needs no solver. It checks all 3,484 local alternatives and 45 size inequalities with integers. Run `python3 -B check_gram.py` for [the output](check_gram.out).
