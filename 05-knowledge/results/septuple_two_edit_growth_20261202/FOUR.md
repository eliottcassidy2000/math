# A uniform four-reversal construction for seven times a power of two plus seven

**PROVED, with explicit finite coefficients.** For every integer $k\ge2$, some circular tournament is at distance at most four arc reversals from a tournament of Hamiltonian path count $7(2^k+1)$. For $k\ge11$ the parent has $k+2$ vertices. All four pairs lie outside one growing chain and have the same labels in every member. The constructed landing board itself has distance **exactly four** from the circular class. Other boards of the same height can be closer. For $2\le k\le10$ the stronger upper bound of two follows from the [small constructions](ENTROPY.md).

The earlier seven–Fermat construction gives the numerical height for every exponent; here the prescribed starting class and finite number of edits are additional constraints. The 13-site two-edit example has a different geometry. [Prior unrestricted construction](../session324_busch_inverse_and_gap_structure_20261113/FERMAT_SEVEN_RAIL.md) · [Original two-edit example](../shadow_entropy_prescribed_switch_20261202/DISTANCE.md)

## A pair of hosts for an arbitrary tournament

For a nonempty tournament $X$ write $H(X)$ for its directed Hamiltonian path count and
$$Z(X)=\sum_{A\subseteq V(X)}H(X[A])H(X[V(X)\setminus A]),\qquad H(\varnothing)=1.$$
There exist two explicit hosts with the same inserted block $X$, having respective heights
$$P(X)=1024 Z(X)+H(X),\qquad 7P(X).$$
In particular, a transitive $m$-site block has $H=1$ and $Z=2^m$, yielding the claimed exponents $k=m+10$. More generally, appending a chain of $s$ vertices after all vertices of a fixed $X$ preserves $H(X)$ and multiplies $Z(X)$ by $2^s$. Each slot must respect the ordinal join, and each new chain site independently chooses its slot.

Here are the hosts. Use blocks $I\to X\to W$, also $I\to W$. Add a vertex $y$ dominated by $X$. It beats exactly $S$ in $I$ and loses to exactly $T$ in $W$. A row is the mask of its outneighbors, locally labeled from zero; set masks also use least-significant bit first.

| Height | Rows of $I$ | $S$ | Rows of $W$ | $T$ |
|---|---|---:|---|---:|
| $P(X)$ | increasing order on 11 sites | 1 | empty | 0 |
| $7P(X)$ | 234,252,249,240,161,192,16,64 | 30 | 6,4,0 | 6 |

To compute the coefficients, split a path immediately before and after $y$. Let $\alpha$ count ordered two-slot covers of $I$ whose second slot begins in $S$; $\lambda$ counts those for which the first also ends in $S$. Let $\beta$ count ordered two-slot covers of $W$ with first slot empty or ending in $T$. Both slots may otherwise be empty. Put $d=H(W+y)$. The exact one-return formula is
$$H=\alpha\beta Z(X)+(H(I)d-H(W)\lambda)H(X).$$
When both slots meet $X$ the guard is $\alpha\beta$. When only the first meets $X$, an empty $I$ suffix gives the extra $H(I)d$ possibilities. When only the second meets $X$, an empty $W$ prefix invalidates $H(W)\lambda$ possibilities. These are the only exceptions to that guard. [Full slot decomposition](../session317_exact_anchor_atlas_20261113/ONE_RETURN_STAR.md)

| Host | $\alpha$ | $\beta$ | $H(I)$ | $d$ | $H(W)$ | $\lambda$ |
|---|---:|---:|---:|---:|---:|---:|
| first | 1024 | 1 | 1 | 1 | 1 | 0 |
| second | 1024 | 7 | 45 | 5 | 1 | 218 |

The decisive equality is $45\cdot5-218=7$. For example, the finite coefficients can be evaluated by the endpoint recursion $E(A,i)=\sum_{j\in A-i,\ j\to i}E(A-i,j)$, with $E(\{i\},i)=1$, and by its converse for starts. Summing over the choice of first-slot subset directly enforces each guard. [Integer replay](rail_check.py)

## Four exterior pairs and a circular starting board

In the second host at $m=1$, name the eight $I$ sites $0,\ldots,7$, the block $8$, the three $W$ sites $9,10,11$, and $y=12$. Retain these block names as $m$ grows. Toggle the four pairs
$$e_0=\{9,12\},\quad e_1=\{1,0\},\quad e_2=\{3,0\},\quad e_3=\{4,6\}.$$
There is a short description of the starting board. Take the directed triangle $A\to B\to C\to A$ on the three chains
$$A=(1,2,3,4),\quad B=(0,5,7,6,X,9,10,11),\quad C=(12).$$
The lengths are $4,k-3,1$. Orient each chain in the written order, then reverse the four displayed pairs to obtain the septuple. The first edit of the displayed list is between $B,C$ and the other three are between $A,B$. This description follows directly by comparing the two lists of rows in the construction. In particular the starting board is circular by clustering the three chains near an inscribed equilateral triangle. Equivalently, reverse the cut of in-neighbors of site 8 to make it a source. The other sites now follow the transitive order
$$9,10,11,1,2,3,4,12,0,5,7,6.$$
Reversing a cut of a transitive order gives a circular board, realized by placing the vertices in ordered consecutive projective positions and moving each switched site to its antipode. Replacing site 8 by a transitive interval preserves this representation. Undoing the four toggles reaches the required target.

For the order $e_3,e_2,e_1,e_0$ of undoing edits the successive counts, with $t=2^m$, are
$$1920t-13,\quad4824t-109,\quad5840t-141,\quad8192t-173,\quad7168t+7.$$
To verify these formulas, $e_1,e_2,e_3$ are internal to $I$, and $e_0$ only changes the apex in $W+y$. Thus every intermediate is a one-return host with the same payload, so each expression is affine in $t$. Independent full-board counts for $m=1,2$ uniquely determine the five lines. In particular the last edit strictly subtracts $1024t-180$.

## What grows with the count

Both the three-chain parent and the septuple landing have trivial automorphism group for every $k\ge11$. Here is a short check independent of the size of the growing chain. Join sites having identical comparisons with every third site. The connected components are transitive intervals: a vertex cannot have two outgoing or two incoming such partners, and along a directed chain each outside comparison propagates. No directed cycle of these pairs can occur because a chain of partners is transitive. Hence every relabeling acts on their quotient and each interval, once fixed setwise, has its linear order fixed pointwise. [Twin-interval proof](BOUNDARY.md)

For the parent the quotient is a directed triangle with the three distinct interval sizes above. For the landing the intervals on the original labels are $0,1,2,3,4,(5,7),6,X,9,(10,11),12$, in this listing order. Inflating $X$ preserves the quotient: if two original singleton intervals were distinguishable by a third site, such a site remains available, while consecutive copies in $X$ are partners. The eleven unweighted quotient rows are $(2026,1020,1017,1008,929,1984,1936,1792,512,1024,286)$. Begin with one color and repeatedly replace the color of each vertex by its previous color together with the multiset of colors it beats. Successive numbers of colors are $5,8,10,11$. Every automorphism preserves these colors, so the quotient is rigid. Thus the doubling term in the path count comes from the choices of which growing sites occupy each of two slots, despite every site being fixed by every automorphism.

## Exact distance of this construction

Let $B_m$ replace site $x$ of a fixed board by a transitive $m$-chain. For each circular board $C$ on the original sites let $e(C)$ count exterior disagreements with $B_1$ and $j(C)$ disagreements incident to $x$. Then
$$\mathrm{dist}(B_m,\mathrm{circular})=\min_C\{e(C)+m j(C)\}.$$
For the upper bound inflate $C$. For the lower bound restrict any circular competitor on the enlarged sites to the exterior and the copy of $x$ with fewest interface errors. This preserves circularity and all exterior errors. The total interface cost is at least $m$ times that copy's cost, and internal errors can only increase the distance. The argument applies to any hereditary class closed under transitive inflation.

For our 12-site exterior the minimum $e(C)$ at **each** $j=0,\ldots,12$ equals four. Here is the entire finite minimization. Choose the outmask of $x$ (4096 choices), reverse the cut of its complement, then find the order with the fewest backward edges on the exterior. If the switched rows are $R_i$, the optimum satisfies $f(\varnothing)=0$ and $f(A)=\min_{i\in A}(f(A-i)+|R_i\cap(A-i)|)$. A switched exterior total order characterizes circularity at the distinguished site. Group the 4096 minima by Hamming distance from its supplied outmask to get thirteen fours. This proves exact distance four for every positive $m$. [Distance replay](rail_distance.cpp)

Run in this directory:

~~~sh
python3 -B rail_check.py
c++ -O3 -std=c++17 rail_distance.cpp -o /tmp/septuple-distance
echo '8170 4092 4089 4080 4001 8128 7952 8000 7680 3072 6144 4096 542' | /tmp/septuple-distance 8
~~~
