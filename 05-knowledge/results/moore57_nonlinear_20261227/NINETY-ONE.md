# Completion with 91 missing words

**PROVED using finite rational inequalities.** If $3250-h$ words of length 3250 over any $\mathbb Z/m_0$, $m_0\ge7$, have exactly two differences in $\{\pm1\}$, 112 in $\{\pm2\}$ and all others zero for each pair, and $0\le h\le91$, they extend to the full family and recover a degree-57 Moore graph. Thus **3,159 words suffice**. No starting family is constructed here.

The [earlier argument](../moore57_overlap_20261227/COMPLETE.md) used an odd cycle among columns supported on two missing labels. Its average-degree guarantee stops at 71. Here fractional entries of a proposed missing column are balanced simultaneously over **all** column sizes. The coincidence with the [level-11 lattice index](../moore57_eleven_20261227/TORUS.md) cannot be explained by a sharp completion limit of 71. The index is exact and the completion bound was sufficient.

## Step 1. Rectangular normalization

Only $72\le h\le91$ needs proof. Use [the middle-bit star and Gram inequality](../moore57_overlap_20261227/COMPLETE.md#1-determine-the-degrees-from-the-rectangular-gram-matrix) with its notation $q=3250-h$, $a=3135-h$, $\Lambda=3135^2-3024h$. The same diagonal estimates $(q-226)\Lambda/3024>(a-2)^2$ and $(q-225)\Lambda/3024>(a-1)^2$ hold. The normalized matrix $K$ has one zero per column in its own row and signs elsewhere. Orient rows to make $K\mathbf1=-a\mathbf1-\delta$ with $\delta$ nonnegative even on the first $q$ rows and positive odd elsewhere. Put $E=\|\delta\|_1-115h$. Then
$$
 2aE+\|\delta\|^2=4h^2+225h,\qquad \|\delta\|^2\ge2\|\delta\|_1-h.
$$
The even excess $E$ is at most four by $4h(h-1)<12(a+1)$. For each odd column sum $l$, $|al+\Lambda|\le115h+4$ by $K^\top K=225I+3024J$. Since $\Lambda=3135a+111h$ and $2a+111h>115h+4$, every $l\le-3135$. The total shortfall is $E$, thus nonnegative.

A column with sum $-3137$ has 56 plus entries. Against each ordinary column of sum $-3135$ the two unit changes must agree in sign since the 112 changes of magnitude two sum to zero modulo four. Thus the entries in the two opposite diagonal positions are opposite. At least $q-2$ columns are ordinary, forcing a positive row sum on the exceptional column's own row, impossible.

The new alternative is a single column of sum $-3139$, with 55 plus entries. The unit changes against each ordinary column have opposite signs, so the visible square block is symmetric. If the two plus supports share $u$ entries and the two opposite positions have common plus indicator $e$, then $55+57-2u=112+2e$. Thus $u=e=0$. Each of the 55 plus rows has only this one plus, giving $\delta_j\ge q-3-a=112$ there, contrary to $\|\delta\|^2\le4h^2+225h<55\cdot112^2$.

## Step 2. Real incidence space

Read the visible and missing rows of the plus supports as matrices $A=A^\top$ and $B$, respectively. The visible degree is 57 and $A^2+A+B^\top B=56I+J$. Let $b_x$ be the size of column $x$ of $B$, and $v_j=57-\sum_x B_{jx}$ the missing degree at missing label $j$. It is nonnegative by the row bounds. Two missing labels occur together in at most one column, since otherwise two visible vertices would share two neighbors.

Use the [shared-block identities](../moore57_overlap_20261227/COMPLETE.md#2-the-overlapping-equations-force-the-image-of-every-known-column) with $F=J-B(I+A)$. The binary matrix $F$ gives a well-defined map $D_0(Bz)=Fz$ on the real column span. Whenever $e_i$ is in the span and $y=D_0 e_i$, those identities give
$$
 B^\top y=F^\top e_i,\qquad \sum_j y_j=v_i,\qquad
 \sum_{j\ne i}y_j^2+(y_i+1/2)^2=v_i+1/4. \tag{1}
$$
Once $y$ is integral, $y_i^2+\sum_{j\ne i}y_j(y_j-1)=0$ forces a binary column with zero diagonal. The first two equalities then let us add vertex $i$, meeting all previous pair constraints and its degree. It suffices to do this once and induct on $h$. If any $b_x=1$, taking that column already gives an integral image.

Assume henceforth that all columns have size zero or at least two. The two moments from the [rectangular reduction](../moore57_overlap_20261227/COMPLETE.md) give a nonnegative budget
$$
 w_j=v_j(v_j-1)+\sum_{x:B_{jx}=1}(b_x-2),\qquad
 \sum_j w_j=h(h-58)\le3003. \tag{2}
$$
In fact $B$ has full row rank. Otherwise a nonzero real vector killed by $B^\top$ has positive and negative support sizes $p,k$, both nonzero since an empty row would cost $57\cdot56>3003$. Each positive label needs at least $57-v_j$ **distinct** negative partners by pair uniqueness, and vice versa. Put $g(k)=\max(0,57-k)\max(0,56-k)$. This costs at least $p g(k)+k g(p)\ge6160$ for $p,k\ge1$, $p+k\le91$, a finite integer comparison.

Choose $i$ minimizing $m=v_i$. Then $m\le6$ by (2). Row $i$ of $F$ has size
$$
 q-58(57-v_i)+\sum_{x:B_{ix}=1} b_x\le q-57(57-v_i)+h-1=57v_i
$$
by pair uniqueness. If $m=0$ then (1) and full row rank give $y=0$. We may assume $1\le m\le6$.

## Step 3. Count opposite fractional residues

Take the residues of $y$ modulo **one**. This is different from reducing the original words modulo $m_0$. The entries are rational by full row rank. Every column sums to zero modulo one by (1). Suppose the fractional support has size $f>0$. Group the nonzero residues into classes $\{\alpha,-\alpha\}$, take a largest such class $S$ of size $s$, and put $t=f-s$. We need no fixed denominator.

A fractional label $j$ occurs in $57-v_j$ columns. Let $r_j$ count the other labels with exactly opposite residue. At most $r_j$ columns can use such a partner. All remaining columns require at least two other fractional labels. Pair uniqueness gives
$$
 2(57-v_j)-r_j\le f-1,\qquad
 w_j\ge 56-r_j+(v_j-1)^2. \tag{3}
$$
For a set of $u$ fractional labels with mean $r_j$ bounded above by $r$, Jensen's inequality gives total cost at least
$$
 L(u,r)=u\big[56-r+(\max\{m,(115-f-r)/2\}-1)^2\big].
$$
Outside $S$ we can take
$$
 r_0=\min\{t,\max\{\min(t,s)/2,\min(s,4m+1)\}\}.
$$
Indeed a class split into $p$ and $k$ opposite entries has mean opposite count $2pk/(p+k)\le(p+k)/2$, except the self-opposite half class. The half class has size at most $4m+1$. If $i$ is not a half this follows from (1). Otherwise (1) initially allows $4m+2$. If there are $4m+2$ halves then $y_i=-1/2$, all the other $4m+1$ halves have absolute value $1/2$ and every other entry vanishes. Any half label needs at least $57-v_j$ other halves by pair uniqueness, forcing $v_j\ge58-(4m+2)\ge32$ on at least six labels, already exceeding (2). This also excludes larger half classes. If $S$ itself is the half class, use $L(s,s-1)$ for its cost.

For all other $S$ use $r=s/2$. Let $d$ be the smallest integer at least three with
$$
 4(s-1)\le d^2(4m+1).
$$
The additive order of $\alpha$ is at least $d$ since all but possibly one of the $s$ entries cost at least the reciprocal square of that order in (1). For a label in $S$, aside from at most $t$ columns touching other fractional classes and at most $r_j$ columns with an opposite partner, every column must contain at least $d$ occurrences of its own residue. Thus
$$
 57-v_j\le t+r_j+(s-1-r_j)/(d-1).
$$
To see the subtraction of $r_j$, one may first use the actual number of columns containing an opposite partner. Those columns consume at least that many of the $s-1$ partners, and the bound increases with the number used. Such single-sign columns cost at least $d-3$ more than the one unit charged in (3). Convexity gives the following lower bound on the cost of $S$, where $v$ is its average of $v_j$ and $p_0=57-t-r$:
$$
 s\big[56-r+(v-1)^2+(d-3)\max(0,p_0-v)\big],
 \qquad v\ge a_0=\max\{m,(115-f-r)/2,p_0-(s-1-r)/(d-1)\}.
$$
Its minimum occurs at $v=\max\{a_0,\min(1+(d-3)/2,p_0)\}$.

## Step 4. The sign of a triple matters

When $d\ge5$ the two classes $2\alpha,-2\alpha$ are distinct residues. Split $S$ into signs of sizes $s/2\pm x$, $x\ge0$. At least $s(57-v)-s^2/2+2x^2$ incidences at $S$ lack an opposite partner. Every one costs at least one unit in (2) and every one on a column of size at least four costs at least two.

In a column of size three without an opposite to the specified label, the two other entries must be fractional. A column with two entries of $S$ must use the same sign twice and the opposite double as the third. Each outside label selects at most one of the two signs, so such columns account for at most $(s/2+x)t$ of these incidences by pair uniqueness. Columns with only one member of $S$ use a pair of outside labels, giving at most $\binom t2$ more. Three equal residues cannot sum to zero. Charging twice and subtracting these allowances gives a second lower bound on the cost of $S$:
$$
 s\big[113-s+(v-1)^2-v-t/2\big]-t^2/16-\binom t2.
$$
Here $4x^2-tx\ge-t^2/16$. Evaluate this bound at $v=\max\{3/2,m,(115-f-r)/2\}$, its minimum on the relaxed interval. Keep the larger of the two lower bounds.

## Exact finite conclusion

Add $L(t,r_0)$ and $(h-f)m(m-1)$ to the appropriate cost of $S$ and subtract $h(h-58)$. This excess decreases as $h$ increases from 72 to 91 for fixed $f,s,m$. It is therefore enough to test $h=91$, all $1\le s\le f\le91$, $1\le m\le6$, and the half case only when $s\le4m+1$. The [standard-library checker](check_missing.py) evaluates the displayed rational expressions without rounding. Among 32,536 cases the minimum excess is **189 for a largest half class** and **$57/4$ otherwise**. This contradicts (2) if any fractional entries exist. Thus $y$ is integral and the induction applies.

For $h=92$ the same estimates give a negative minimum at $(f,s,m)=(92,82,3)$. This is a failed inequality certificate, not a partial word family. The proof gives no sharpness claim at 91. Run `python3 -B check_missing.py` for [the exact output](check_missing.out).
