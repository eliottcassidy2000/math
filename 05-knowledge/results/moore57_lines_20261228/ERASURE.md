# A five-branch extension test from one line

**PROVED.** Retain 52 branches of 56 slots with reciprocal permutation tables of girth at least five. Let $M$ join slots in different branches without a direct or two-step route. Suppose $M$ has an edge partition into 280 cliques of size 52, split into five parallel classes of 56 cliques. Call the cliques lines. For a line $i$ let $A_i$ consist of retained slots neither on $i$ nor adjacent to any slot on $i$ in the retained graph. Each $A_i$ has 208 slots.

> A completion exists if and only if **some one** $A_i$ contains two whole lines. In that case every $A_i$ is a disjoint union of four whole lines, one from each other class. These containments give the ten internal matchings.

Thus one can erase a fifth branch from a [four-branch exterior](../moore57_local_20261227/EXTERIOR.md). After the five parallel classes are verified, a single witness suffices. The 52 retained branches supply 1,326 tables. The recovered incidence supplies 260 more. The last ten need no trial. This strengthens the [earlier conditional inverse](../moore57_exact_branch_erasure_20261201/README.md) at five erasures by giving a sufficient local test.

If a valid partition exists, edgewise common-neighbor recognition from the four-branch proof still finds it. The within-common-neighborhood degree of a true line member is at least 49, versus at most 18 outside. In the disjointness graph, common-neighbor counts separate the same parallel class (at least 54) from distinct classes (at most 20). Hence extensions are unique up to the names of erased branches and their slots. It remains **OPEN** here whether the two-line witness is automatic from the five parallel classes.

## Real matrix and integer counts

Let $L$ be the retained adjacency, $N$ the slot-by-line incidence and $H$ the adjacency joining disjoint lines of different classes. Every line has four such neighbors in each other class. Put $P_s=I_s\otimes J_{56}$. The [real matrix step](../moore57_local_20261227/EXTERIOR.md) applies since $52-16=36>0$. In detail,
$$
 L^2+L+NN^t=56I+J-P_{52},\qquad K=N^tN=52I+J-P_5-H.
$$
On contrasts (zero sum in each branch), $K\ge36I$ and $L$ commutes with $NN^t$. Thus $LN=NT$ with $T$ symmetric, since $T$ commutes with $K$ and $KT$ is symmetric. Taking $D=-I-T$ on contrasts and $J_5-I_5$ on class constants yields
$$
 A=J-N-LN=ND,\qquad D^2+D=4I+H.
$$
Here $D$ is real symmetric and each column sums to zero in its own class and one in each other class. $A$ is the binary matrix of the sets above by the missing-route property. Each column has four ones per retained branch, and each row has four ones per erased class.

Write $S=N^tA=KD$. This is symmetric, as $D$ commutes with $K$. Two useful integer equations are
$$
 NS=52A+16J-AH,\qquad A^tA+S=K(4I+H). \tag{1}
$$
For the first use $NS=AK$. For the second use $A^tA=KD^2$. In particular two lines $i,k$ adjacent in $H$ satisfy
$$
 |A_i\cap A_k|\le64.
$$
Indeed $K_{ik}=0$ and $(KH)_{ik}\le52+12$ by counting the 16 neighbors of $k$, four in the class of $i$.

Join $i$ to $l$ in $E$ when $S_{li}=52$, equivalently $N_l\subseteq A_i$, identifying columns with their supports. This gives an undirected graph with no loops. In fact $E\subseteq H$. Containment implies $N_l$ misses $N_i$, and if $i,l$ were in one class then $K_{li}=0$ and $(KH)_{li}\le16$, contradicting (1). Any partial entry $S_{li}<52$ is at most 16 by applying (1) at a zero of $A_i$ on $N_l$. The whole lines in $A_i$ are pairwise disjoint, as a shared row would have $(NS)_{xi}\ge104>68$. In particular the $E$-degree is at most four.

## Two whole lines force four

If a nonzero binary vector $y\in\operatorname{im}N$ has $k\le2$ ones in each retained branch, it contains a whole line. Write $y=Nt$ and balance the five class sums of $t$ to $k/5$ by adding class constants of total zero. Then
$$
 0\le N^ty=52t+(4k/5)\mathbf1-Ht.
$$
At a minimum coordinate this gives $\min t\ge-k/45$. In any row with value one some coefficient is at least $1/5$. Every row through that coefficient has sum at least $1/5-4k/45>0$, proving the claim.

Subtract the whole lines already in $A_i$. If there are at least two, apply the claim to any nonempty remainder and repeat. Thus degrees in $E$ can only be 0, 1 or 4. Call degree-four labels good and the rest deficient.

For a good $i$, the column $D_i$ is exactly its binary $E$-column. Indeed $N(D_i-E_i)=0$ forces the difference to be constant on each class by injectivity on contrasts. If the five class counts in $E_i$ are $k_c$ and $i$ lies in class $a$, then $D_{ii}=-k_a/56$ since $E_{ii}=0$. On the other hand
$$
 D_{ii}=4-\|D_i\|^2=(\textstyle\sum_c k_c^2-4)/56\ge0.
$$
Equality forces $k_a=0$ and all other counts one.

For a deficient $i$ with a single whole line $j$, put $y=A_i-N_j$ and $m=N^ty$. By (1),
$$
 Nm=52y+12\mathbf1+NH_j-(AH)_i. \tag{2}
$$
Every $m_l\le13$. Indeed $m_l\le16$ to start, also for $l=j$ where it is zero. Among at least 36 zeros of $y$ on $N_l$ there is one with $(NH_j)_x\le1$, since the 16 lines in $H_j$ other than a possible copy of $l$ each meet $N_l$ at most once. Now apply (2).

## Good labels cannot border deficient ones in $E$

Suppose a good $j$ has a nonempty set $B$ of deficient neighbors among its four neighbors $F$. Each $i\in B$ has only $j$ as whole neighbor. The column $j$ of $D^2+D=4I+H$ gives
$$
 \sum_{i\in B}(A_i-N_j)=N\eta,\qquad
 \eta=H_j-E_j-\sum_{i\in F\setminus B}(E_i-e_j).
$$
All positive entries of $\eta$ are ones supported on at most 16 labels. Any negative coefficient would leave a negative row on its line, since at most 16 of its 52 slots meet positive lines. Hence $\eta\ge0$ and its mass is $3|B|>0$.

On any positive line of $\eta$, the left side must supply at least 52 contacts, each summand contributing at most 13 by (2). This forces $|B|=4$, exactly 13 contacts from each summand and no overlaps among the positive lines. Thus $\eta=H_j-E_j$ consists of 12 lines, three in each class other than that of $j$.

Fix $i\in B$. Its $y=A_i-N_j$ lies in the union of those 12 lines. Any other line meets at most nine of them, or at most twelve if in the class of $j$. A positive row of $y$ contains one of the 12 lines, three further lines outside the class of $j$, and one in that class. Hence
$$
 (Nm)_x\le13+3\cdot9+12=52.
$$
Equation (2) gives $(AH)_{xi}\ge12$ there. But summing over the 156 positives requires $156\cdot12$ contacts, while $\sum_{x\in A_i}(AH)_{xi}\le16\cdot64$. This contradiction excludes $B$.

Consequently good labels are also isolated from deficient ones in $H$ by $D^2+D=4I+H$. If any good labels exist, there are equally many $g$ in each class by the $E$-matchings. We have $g\ge4$ from the $H$-degrees, and $g=4$ is impossible. In that case $H$ restricted to the good labels is complete across classes. On the 15-dimensional rational contrast space there, $D=E$ would satisfy $D^2+D=4I$. The irreducible quadratic $z^2+z-4$ requires even dimension. Thus $g\ge5$.

## The two types cannot coexist

Assume $g\ge5$ and $i$ deficient. Write $a$ for the class of $i$. Any good line $l$ satisfies
$$
 S_{li}=4\quad(l\text{ in }a),\qquad S_{li}=3\quad(l\text{ outside }a).
$$
Indeed $S_{li}=S_{il}$ counts the four lines in $E_l$ meeting $i$. Every one in a different class from $i$ meets it by the separation in $H$.

**Degree zero.** Put $m=S_i$. Then $\sum m_l=1040$, each $m_l\le16$, and (1) gives
$$
 \sum m_l^2=\sum_{x\in A_i}(Nm)_x\ge68\cdot208-16\cdot64=13120.
$$
Fix a good line $l$ in $a$. Each label $k$ outside $a$ with $m_k\ge13$ is deficient, so its line meets $l$. Their sum of counts exceeds 16, forcing the meeting into $A_i$ by (1). There are at most $4\cdot4=16$ such labels. Class $a$ itself contributes at most $208/13=16$ more. Thus there are at most 32 entries at least 13. Similarly, fixing a good line in each of the four classes other than $a$, at most $3\cdot4=12$ entries at least 14 occur outside each such class. Each is counted at least three times, giving at most 16 entries at least 14. Hence
$$
 \sum m_l^2\le12\cdot1040+16\cdot64+16\cdot13-140g\le13012.
$$
Here the two positive corrections bound $m_l(m_l-12)$ on the largest 16 and the next 16 entries. Each group of five good lines, one per class, contributes a negative correction of $4\cdot8+4\cdot3\cdot9=140$. This contradicts the lower bound.

**Degree one.** Let $j$ be the only neighbor. It is deficient by separation in $E$. Use $y,m$ from (2), so $\sum m_l=780$ and $m_l\le13$. Good lines have $m_l=3$ in the classes of $i$ and $j$ and 2 elsewhere. The total of $m_l(10-m_l)$ on good lines is $90g$.

Fix a good $l$ in class $a$ and let $u=m_l=3$. Each label $k$ outside $a$ with $m_k\ge11$ meets $l$. At most $4u$ such labels meet $l$ on the positive rows of $y$. On a zero row of $y$ through $l$, at most one such label can occur by (2), since $(NH_j)_x\le5$. This costs at least $u-1$ units of $(NH_j)_x$. Its sum over $N_l$ is at most 16 since $l$ is good and every label of $H_j$ is deficient. Thus the count outside $a$ is at most
$$
 4u+\lfloor16/(u-1)\rfloor=20.
$$
Within $a$ there are at most $\lfloor156/11\rfloor=14$ further entries at least 11. We obtain the incompatible bounds
$$
 8960=64\cdot156-16\cdot64
 \ \le\sum m_l^2=\sum_{x:y_x=1}(Nm)_x
 \ \le10\cdot780+34\cdot39-90g\le8676 .
$$
This proves the dichotomy. With one good label every label is good, so $D=E$ and the block identities give the full Moore equation. Conversely in an actual completion every erased slot has one internal neighbor in each other class, producing its four whole lines. No existence claim for the system of 52 retained branches follows.
