# Common exterior rows force support 119 and rank 195

**PROVED conditional on a degree-57 Moore graph, with finite integer inequalities.** At any root choose any four branches. On their 224 slots write $N$ for the $2968\times224$ incidence of the 53 exterior branches. Work over $\mathbb F_{71}$.

* Every solution of $Nf=0$ varying within a branch has at least **119 nonzero slots**. The same holds after adding four independent branch constants of sum zero. At any nonzero scale at least **83 slots** are outside $\{0,1,-1\}$.
* The joint dimension of the global $7$ and $-8$ eigenspaces supported on the 224 slots is at most **26**, and $\operatorname{rank}_{71}N\ge195$. This improves the [previous joint bound of 42](../moore57_four_20261227/FOURTEEN.md#a-joint-bound-using-only-the-exterior-rows).
* On **any 118 slots** in the four branches, arbitrary values extend to the global $-8$ or $7$ eigenspace, in $71^{1402}$ or $71^{1611}$ ways respectively. Indeed, by the [dual criterion](../moore57_nonlinear_20261227/SEVENTY-ONE.md#three-entire-branches) failure requires a nonzero opposite eigenfunction supported there. Its branch sums vanish, so it varies within a branch, contradicting the first assertion.

Every row uses one slot of each branch. Each slot occurs in 53 rows, and no pair occurs twice. Thus of the 56 possible partners of a slot in a different branch, exactly three are missing. The proof retains which pairs lie on a **common row**, without assumptions on the six internal permutations. Write $p(n)=\lfloor3n^2/8\rfloor$ for an upper bound on cross-branch pairs among $n$ slots, by Cauchy–Schwarz.

## A triangle bound on large residues

Use absolute values of least residues in $[-35,35]$. If every value has absolute value at most 17, the equations lift to ordinary integer equalities as $4\cdot17<71$. This contradicts the [real kernel calculation](../moore57_four_20261227/ADDRESSES.md#why-four-sign-classes-fail-without-any-computation), since it permits only branch constants. Briefly, on branch contrasts $N^tN=56I-D-D^2$ for the internal cubic adjacency $D$, positive definite over the reals. Branch constants and contrasts have orthogonal images.

Consequently at every nonzero scaling there is a slot of magnitude at least 18. Each of its 53 rows contains another slot of magnitude greater than five, since three smaller ones cannot cancel it. The partners are distinct. This gives at least 54 such slots, also at twice the scaling.

Call the slots with $|f|>1$ the tail. Write $r_i$ for its size on branch $i$, $r=\sum r_i$. At least $108-r$ slots satisfy both $|f|>5$ and $|2f|>5$, by inclusion-exclusion inside the tail. Call these slots marked. Put an edge between distinct tail slots whose values sum to a residue of magnitude at most two.

Every tail slot $x$ in branch $i$ with $|f(x)|>3$ must see another tail slot on each of its 53 rows. There are at most $r-r_i$ such partners. Thus $r-r_i\ge53$, and at least $106-r+r_i$ of the rows use just one such partner. Each gives a different edge in the tail graph since the two remaining values have magnitude at most one.

For a marked $x$, every neighbor $y$ satisfies $|f(y)|>3$. Moreover $x$ belongs to no triangle. Otherwise adding two nearly vanishing pair sums and subtracting the third gives $|2f(x)|\le6$. Equality six would give $f(x)=\pm3$, also impossible. Thus when $x,y$ are as above their neighborhoods are disjoint. For the partners $y$ in other branches $j$ the two degree bounds imply
$$
 r_i+r_j\le3r-212 .
$$
A branch $i$ housing a marked slot must therefore satisfy
$$
 r-r_i\ge53,\qquad
 \sum_{j\ne i:\ r_i+r_j\le3r-212} r_j\ge106-r+r_i.
$$
For $54\le r\le82$, summing $r_i$ over all qualifying branches never reaches $108-r$. The [integer checker](check_parallel.py) scans the sorted profiles through 83. For example at 82 the capacity is at most 20 and the demand is 26. This proves $r\ge83$.

## Counting the rows with two active slots

Write $u$ for the support size. The argument here applies also to a subspace $W\subseteq\ker N$ containing no nonzero branch-constant vector. A slot now carries its linear functional on $W$ and is active when that functional is nonzero. The number of slots carrying the same nonzero functional up to sign is at most $u-83$. Indeed evaluate on a member of $W$ taking that functional to 1 and apply the tail bound. Every tail slot is active.

No row contains just one active slot. Write $E$ for the number of rows with exactly two active slots. These carry opposite functionals. Counting active incidences and comparing to active pairs gives
$$
 53u-p(u)\le E .
$$
A two-hit row uses one fewer pair than incidences, a three-hit row uses equally many, and a four-hit row uses two extra pairs. A sign class of size $h$ contributes at most $h^2/4$ opposite pairs. Thus $E\le u^2/4$ first forces $u\ge85$. Put $m=u-83$ and write $u=am+b$ with $0\le b<m$. By convexity, filling sign classes to capacity first gives
$$
 E\le O(u)=\left\lfloor\frac{am^2+b^2}{4}\right\rfloor .
$$
The lower bound exceeds $O(u)$ for every $85\le u\le118$, by 72 at 118. This proves the support assertion by taking $W$ to be a line. At 119 the two bounds alone leave slack five.

## Projecting by whole classes of proportional slots

For $\dim W=k$ put $t=224-u$. Call its identically zero slots known. Let $F$ count the rows with just one known slot, and $G$ those with all four known. The rows with exactly two known are the $E$ rows above. Since $53t=F+2E+4G$ and $E+6G\le p(t)$,
$$
 3F\ge159t-4E-2p(t).                                           \tag{1}
$$
We bound $E$ by a table $B_k(t)$, writing $-1$ for an impossible state. Initially $B_1(t)=\min(p(t),O(u))$ for $0\le t\le105$. For the recursion take $k\ge2$.

Partition the active slots into classes $S$ of **proportional** functionals, allowing all nonzero scalars. On restricting $W$ to the kernel of one of these functionals, exactly the $s=|S|$ members of its class become known. The new dimension is $k-1$. Put $b_s=B_{k-1}(t+s)$. Disallow sizes with a negative or unavailable entry. Let $e_S$ count the $E$ rows whose two active slots belong to $S$. They give a bipartite graph of opposite functionals within $S$, so $e_S\le a_s=\lfloor s^2/4\rfloor$ and $\sum_S e_S=E$.

For this $S$ let $f_1,f_3$ count the $F$ rows with one or three of their active slots in $S$. Exactly two is impossible, since the third would be proportional too. The new two-active count is at least $E-e_S+f_1$. Also $e_S+3f_3\le p(s)$ by counting pairs within $S$. The number of pairs of a known slot and an $S$ slot occurring on a row is
$$
 4e_S+f_1+3f_3\ge s\max(0,t-51).
$$
Indeed each branch has at most 42 known slots by the [exterior frequency bound](../moore57_four_20261227/FOURTEEN.md#a-joint-bound-using-only-the-exterior-rows), and at most nine other-branch partners per slot are missing. Combining gives an upper bound required **for each occurring size**,
$$
 E\le c_s=\min\{b_s+a_s,\ b_s+4a_s+p(s)-s\max(0,t-51)\}.
$$
Discard sizes with $c_s<0$.

The key is to sum over **all** classes. Each $F$ row contributes three to $\sum_S(f_1+3f_3)$. Therefore
$$
 3F\le\sum_S\bigl(b_s-E+p(s)\bigr).
$$
For any nonnegative integer $l$, add $lE\le l\sum_S a_s$ and use (1). Since $\sum_S s=u$, at least one occurring size must satisfy
$$
 [u+(l-4)s]E\le u\bigl(b_s+p(s)+l a_s\bigr)-s(159t-2p(t)).       \tag{2}
$$
Also some occurring size satisfies $sE\le u a_s$. The witnessing sizes may be different.

For each $l=0,\ldots,59$ take the largest possible upper bound on $E$ over the remaining sizes using (2) and $E\le c_s$. If the coefficient of $E$ in (2) is nonpositive, the best choice is $c_s$ if feasible, otherwise discard this witness. Repeat with $sE\le u a_s$. Take the minimum of the resulting bounds, $p(t)$ and $O(u)$. A missing witness or a bound below $\max(0,53u-p(u))$ excludes the state. These operations only weaken necessary conditions. They give the following last few rows of the table, listed from $t=0$ through the last allowed $t$.

| $k$ | Upper bounds $B_k(t)$ |
|---:|---|
| 24 | 0, 0, 1, 3, 6, 9, 13, 18, 15, 7 |
| 25 | 0, 0, 1, 3, 6, 9, 13, 8, 0 |
| 26 | 0, 0, 1, 3, 6, 9, 1 |
| 27 | 0, 0, 1, 3, 2 |
| 28 | 0, 0, 1 |

## Why the last dimension fails

Let $K$ be one exterior row. In $\ker N$, subtract each slot value of $K$ throughout its own branch. These four offsets sum to zero. The normalized space vanishes on $K$, has no nonzero branch constants, and has dimension $\dim\ker N-3$. Suppose it contains a subspace $W$ of dimension 27. By the table its only known slots are the four in $K$.

A slot outside $K$ is good if it meets each of the three available slots in $K$ on a row. No row other than $K$ can meet $K$ twice. Each member of $K$ misses only nine other-branch partners, so at most 36 of the 220 outside slots are bad. Each bad slot is on at most two rows meeting $K$, contaminating at most four other outside slots. As $36+4\cdot36<220$, choose a good slot $x$ whose three rows meeting $K$ use six further good slots. These six are distinct since no pair repeats.

Project by $x$. At most two slots can become known since $B_{26}$ ends at six. If two become known, each of the three rows through $x$ and $K$ has exactly two active entries left, since it cannot have one or zero. This contradicts $B_{26}(6)=1$. Hence only $x$ becomes known. The three rows now give three disjoint opposite pairs of the six good slots.

Project by a member of one pair. At least that pair and at most three slots become known. If three, another pair must remain, contrary to $B_{25}(8)=0$. Thus exactly two become known. Project by a second pair. Again exactly two become known since $B_{24}$ ends at nine. This leaves one of the original three opposite pairs.

Each of the four newly known good slots in these two projections had two further rows meeting $K$ besides its row through $x$. These eight rows are distinct. Otherwise a row contains two of those four slots and one in $K$, hence is entirely known. It cannot contain $x$ because its pair with either good slot has already been used. It would then have to contain three of the four slots, repeating one of the two opposite pairs. The same reasoning shows each of the eight rows contains just its one slot of $K$ and one newly known good slot among the known positions. Thus there are at least $8+1$ two-active rows, contradicting $B_{24}(9)=7$.

Consequently $\dim\ker N-3\le26$. The [joint decomposition](../moore57_four_20261227/FOURTEEN.md#a-joint-bound-using-only-the-exterior-rows) identifies this dimension with the sum of the two supported eigenspace dimensions. This proves the rank claim.

Run `python3 -B check_parallel.py` here with Python 3 and assertions enabled. The [output](check_parallel.out) records the tail profile capacities, support transition and dimension bounds. No permutation search or solver is used. These bounds leave open the existence of a nonconstant kernel vector and the existence of the graph.
