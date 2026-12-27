# Four overlapping branches and 180 free entries

**PROVED conditional on a degree-57 diameter-two Moore graph, with finite integer comparisons.** At any root, prescribe arbitrary residues modulo 71 on three entire branches of leaves and **any twelve more leaves in a fourth branch**. These 180 values extend to a global $-8$ eigenfunction in exactly $71^{1340}$ ways, and to a global $7$ eigenfunction in exactly $71^{1549}$ ways. There are no linearity, alignment or group assumptions on any of the six matchings. The estimates below do not prove unrestricted extension to all 224 slots.

By the [orthogonal complement argument](../moore57_nonlinear_20261227/SEVENTY-ONE.md#three-entire-branches), it suffices to exclude a nonzero vector supported on these slots and belonging to the **other** eigenspace. In fact evaluation at the root kills the constant term. The ranks of the two eigenspaces are respectively 1520 and 1729. Such a vector must sum to zero on every branch by the parent equation. We will only use the eigenvalue equation **where the vector vanishes**, together with those zero sums.

## One more route through the fourth branch

Name the fourth branch $D$. Suppose at most $m=12$ of its 56 slots are nonzero. Letters $A,B,C$ stand for the other three branches, their lists of 56 field elements, or their sets of distinct values as indicated. Order the set sizes $a\ge b\ge c$. If $a=1$, each of the first three lists is constant and hence zero, since 56 is a unit. Every leaf of $D$ then has value zero by following a matching to any exterior branch.

All 53 exterior branches provide triples from $A,B,C$ summing to zero whenever their fourth neighbor in $D$ is zero. Each zero slot in $D$ itself also gives such a triple. **No pair of slots from different lists can be used twice**, by absence of quadrilaterals. We therefore have at least $54(56-m)$ triples. For a given slot in $A$, its 53 exterior routes use 53 distinct slots of $D$, by the same fact. At least $53-m=41$ yield triples and we gain one more if its direct $D$ partner is zero.

Write $n_B(y)$ for the multiplicity of label $y$ in list $B$. For each label $x$ of $A$ define the maximum possible number of disjoint pairs at that slot,
$$
 M(x)=\sum_y\min(n_B(y),n_C(-x-y)).
$$
Thus $M(x)\ge41$, and $M(x)\ge42$ for **good** labels, those having at least one occurrence with a zero partner in $D$. All occurrences of the other labels together occupy at most twelve slots. Also
$$
 \sum_{x\in A}n_A(x)M(x)\ge54\cdot44=2376. \tag{1}
$$
The same statements hold on permuting $A,B,C$.

## The price of a repeated difference

Put $R_C(t)=\sum_y\min(n_C(y),n_C(y+t))$. Think of a multiset as a stack of cells at each residue. Its intersection with a translate has this many cells. Two copies of the reflected $C$ list intersect $B$ in $M(x),M(y)$ cells. Hence
$$
 R_C(x-y)\ge M(x)+M(y)-56.
$$
On the other hand
$$
 \sum_{t\ne0}R_C(t)=56(c-1)-\Delta_C,\qquad
 \Delta_C=\sum_{\{v,w\}\subset C}|n_C(v)-n_C(w)|.
 \tag{2}
$$
Indeed twice the minimum is the sum minus the absolute difference. In particular $26\min(70,2a-2)\le56(c-1)$ by the sumset bound proved below.

Suppose $2\le a\le35$. If there are $q$ labels of $A$ that are not good, count nonzero differences first of all labels, then of a good and an arbitrary label, then of two good labels. These nested sets have sizes at least $2a-2,2a-q-2,2a-2q-2$. The successive guarantees are 26, 27, 28, so
$$
 56(c-1)-\Delta_C\ge 56(a-1)-3q .
$$
As $q\le12$, this forces $a=b=c$. Apply the inequality again with $C$ the list of **largest** dispersion $\Delta$. Since $q$ labels of $A$ have total multiplicity at most twelve, the differences between those labels and the rest alone give $\Delta_A\ge56q-12a$. Thus
$$
 56q-12a\le\Delta\le3q .
$$
For $a=2,3$ this forces $q=0$. Otherwise $\Delta\le36a/53<a-1$. Any nonconstant integer multiplicity list costs at least $a-1$ by separating its minimum entries from the rest. Hence all three lists are uniform on their supports.

Now $a\mid56$ and $a\le35$, so every $M(x)$ is a multiple of $56/a>1$. Its lower bound 41 rounds up to at least 42. Equation (2) and the $2a-2$ distinct nonzero differences force equality $R_C(x-y)=28$ for every distinct $x,y$ in $A$. Therefore every $M(x)=42$, contradicting (1) since $56\cdot42=2352$.

## Large alphabets leave too few holes

For $a\ge36$ use two further inequalities. Let
$$
 P(a,b,c)=\min_{0\le t\le c}\{bc-t(\min(71,b+c-t)-a)\},
$$
with integer $t$. In the bottom layer of $B,C$, at most $P(a,b,c)$ ordered pairs sum into $-A$, by the truncated sumset bound below. The higher layers together can give at most $(56-b)(56-c)$ additional pairs. Thus
$$
 41a\le \sum_{x\in A}M(x)\le P(a,b,c)+(56-b)(56-c). \tag{3}
$$

In the entire $A,B$ product at least $(71-c)\max(0,a+b-71)$ pairs have sum outside $-C$, just by intersection of translated supports. All but at most $3\cdot56=168$ pairs occur at exterior leaves. The three omitted routes are direct or through one of the two other selected branches. At an exterior leaf the pair sum must be the negative of the $C,D$ sum. A zero $D$ slot never gives a sum outside $-C$. For each of the other $m$ slots, at most $71-c$ distinct labels of $C$ can contribute, plus at most $56-c$ extra occurrences. No $C,D$ slot pair is repeated. Consequently
$$
 (71-c)\max(0,a+b-71)\le168+12\min(56,127-2c). \tag{4}
$$
None of the 23,086 triples $36\le a\le56,\ 1\le c\le b\le a$ satisfies (2)'s difference bound, (3) and (4) together. See [the integer checker](check_overlap.py) and [output](check_overlap.out). This finishes the exclusion. The large-alphabet exclusion also survives $m=13$. The uniformity argument for smaller alphabets uses $m=12$.

## The additive input

For completeness, the needed case of Pollard's inequality has a short transform proof. For sets $U,V$ of sizes $u\ge v$ in $\mathbb F_{71}$ let $r$ count their ordered sums. Then
$$
 \sum_s\min(t,r(s))\ge t\min(71,u+v-t),\qquad 1\le t\le v.
$$
Induct on $v$. The result is immediate for $v=1$ or $u=71$. Otherwise translate $V$ so that $s=|U\cap V|$ lies strictly between 0 and $v$. If every translate meeting $U$ lay inside it, $U$ would be invariant by a nonzero difference of $V$, impossible in the prime group. Translating only permutes the histogram.

The sum histogram splits into that of $(U\cup V,U\cap V)$ and that of $(U\setminus V,V\setminus U)$ by expansion. When $s\ge t$ keep only the first and use induction. When $s<t$, the first contributes its full mass $s(u+v-s)$ and there is room for at least the second truncated at $t-s$. Induction adds $(t-s)(u+v-s-t)$ because $u+v-s\le71$. This gives the required bound. Taking $t=1$ proves the difference estimates. For (3) the truncated mass on a prescribed set of size $a$ is at most $at$, so at least $t(\min(71,b+c-t)-a)$ pairs lie outside it.

**Scope.** This argument excludes an obstruction supported on a thin fourth branch. It does not forbid a global eigenfunction taking arbitrary values elsewhere, nor does it assert that an obstruction must exist for a larger set.
