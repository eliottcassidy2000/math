# What 71 detects in the matching equations

**PROVED conditional on a degree-57 Moore graph.** Let $A$ be its adjacency matrix. Over $\mathbb F_{71}$, **any** assignment of values to the 168 leaves of **any three branches at any root** extends to a global function $f$ with $Af=-8f$. There are exactly $71^{1352}$ extensions. The proof uses the overlap of the matchings on all 54 other branches. It allows arbitrary permutations. The result also holds on any set of up to 91 leaves spread over arbitrarily many branches, with $71^{1520-|S|}$ extensions on a set $S$ of that kind.

## The two occurrences of 71

The [level-11 calculation](../moore57_eleven_20261227/TORUS.md#the-resulting-quotient-is-exactly-the-next-fibonacci-factor) gives a cyclic quotient of order 71 with Paley operator $R=56$, Fibonacci square $D=25$ and $D^2=57$. Recall $P(R)=0$ on contrasts for $P(X)=X^2+X+3$. That index comes from imposing the fifth-root equation on $1+R$.

There is an independent way to see precisely this prime from the matching equations. On the integral sum-zero lattice $L$ put $K=2A+I$. The Moore equation gives $K^2=225I$. The two possible scalar substitutions in $P$ give
$$
 P(-15)=213=3\cdot71,\qquad P(15)=243=3^5.
$$
Thus **71 is the only prime other than 3** where the two polynomial equations $P(K)=0$ and $K^2=225I$ can hold on a nonzero common mode. On that mode $K=-15=56=R$ and $1+K=-14=57=D^2$ modulo 71. The orientation of $R$ here is the one in the linked calculation. This singles out the same scalar without fitting a deletion threshold.

Over the rationals $A$ on contrasts has eigenvalues $7,-8$ of multiplicities $1729,1520$ by the trace and total dimension. This splitting works over the integers localized at 71 as well, since the two projectors only divide by 15. Hence the 71-primary part of $L/P(K)L$ is **exactly** $(\mathbb Z/71)^{1520}$, with $K$ acting by 56. Modulo 71 the kernel of $P(K)$ on contrasts is the entire $-8$ eigenspace $E_-$. This gives an action of the scalar quotient. A specific injection of the eleven-letter data into a branch still needs labels.

For comparison the pairs $(P(-g),P(g))$ at the four divisors $g=1,3,5,15$ of 15 are $(3,5),(9,15),(23,33),(213,243)$. Here $g^2=4d-3$ gives degrees $1,3,7,57$. The pentagon has irrational gap $\sqrt5$. The appearance of 23 and 33 in this table by itself imposes no Hamiltonian path condition.

The old [missing-word argument](../moore57_overlap_20261227/COMPLETE.md#3-find-an-integral-column-even-without-a-singleton) used an independent inequality. With $h$ missing, the forced average degree on one component exceeds $h/2$ when $115-h-(1+\sqrt{1+4(h-58)})>h/2$ in the range $h\ge58$. This stops at 71. The [new proof through 91](NINETY-ONE.md) bypasses that inequality. The index and the sufficient bound therefore have different explanations.

## Three entire branches

Work over $\mathbb F_{71}$. Constants and the two eigenspaces $E_+,E_-$ for $7,-8$ are an orthogonal direct sum for the ordinary bilinear dot product. Indeed $3250$ is a unit and the three eigenvalues are distinct. Restriction $E_-\to\mathbb F_{71}^S$ fails to be onto exactly when a nonzero vector $z$ supported on $S$ annihilates $E_-$. Such a vector has $(A-7I)z$ constant. For a set of leaves this constant vanishes by evaluating at the root. Thus we need only rule out a 7-eigenvector supported there.

Take $S$ to be three branches of leaves. The induced graph is 2-regular. Each component cycles through the three branches in order because of the perfect matchings, with length $3m$ for some $m\le56$. The equation along this component is
$$
 z_{j+1}=7z_j-z_{j-1},\qquad z_j=a\,29^j+b\,49^j .
$$
Indeed 29 and 49 are the two reciprocal roots of $X^2-7X+1$ modulo 71. Both have order 35 (raise to powers 5, 7 and 35). The link to the Fibonacci step is exact at the level of these two roots as well. In the quotient,
$$
 29=3D^2,\qquad 29^7=D,\qquad (29^3)^7=D^3=5 .
$$
Indeed $3^7=57=D^2$ and $D^5=1$. Thus each circuit through three branches advances the first mode by $29^3$, and seven such circuits advance it by the inverse of $57$. The reverse mode inverts all these multipliers. This refers to solutions of the recurrence on the three branches before imposing the exterior equations.

Hence a nonzero component requires $35\mid m$, forcing $m=35$. There is room for only one such component. On each branch of that component each value occurs at most twice. The parameter $u=29^j$ runs over the subgroup of order 35 once in that branch since $\gcd(3,35)=1$, and $au+b/u=c$ is a nonzero polynomial equation of degree at most two after clearing $u$.

Choose a leaf with nonzero value $c$. Follow its edge into each of the 54 outside branches. At the target the contributions from the three marked branches must sum to zero. If just one other nonzero leaf contributes, its value is $-c$. There are at most four such partners on the other two marked branches together. No partner can occur twice since that would give a 4-cycle. Therefore at least $2\cdot54-4=104$ distinct partners are needed. Only $2\cdot35=70$ are available. This proves surjectivity and the dimension count.

## How many outside equations fail?

**PROVED conditional on the presence of the 105-cycle.** Start with any nonzero solution of the 7-recurrence on the three selected branches, extended by zero elsewhere. At least **2,136 exterior leaf equations in at least 39 distinct branches** must fail. In particular, retaining any 16 of the 54 exterior branches suffices to detect every such wave.

Write $H=\langle 29\rangle$. Each branch sees the same multiset $au+b/u$ on $H$. For distinct $u,v$, equality of values requires $uv=b/a$ and opposite values require $uv=-b/a$ since $-1\notin H$. With both coefficients nonzero these two possibilities exclude each other. If $-b/a\in H$, then squaring permutes $H$, giving one zero and exactly one opposite for every nonzero term. Otherwise there are no zeros and no opposite pairs. With only one nonzero coefficient there are again no zeros or opposites. Let $w$ denote the number of active slots per branch, respectively 34 or 35.

Let $n_j$ count exterior leaves hit by precisely $j$ active slots. Then
$$
 n_1+n_2=\sum_j\left(j-\binom j2\right)n_j
       =162w-3w^2+6(2w-35).
$$
Indeed each pair of marked branches has $w^2$ active pairs. Exactly $2w-35$ are joined directly and the same number meet via the third marked branch. These two bijections on the 35 slots are shifts by one and two places along the cycle, in suitable directions. With a zero, its occurrences are separated by 35 steps, so neither shift matches zeros. Every remaining pair meets at exactly one exterior leaf by the sharp route property. This proves the pair count even when the intermediate slot on the third branch has value zero.

For $w=35$ all $2,205$ single and double hits fail. For $w=34$ there are 2,238 such hits, with at most $3\cdot34=102$ cancellable opposite pairs. Triple hits were left completely unrestricted. The branch count follows from $38\cdot56<2136$.

**Application to changes of coordinates.** Give each of three branches a marked zero slot, split the other 55 as desired into five elevens, and prescribe on each eleven the residues from a chosen functional on the Fibonacci quotient, in any order. Even incompatible choices on the three branches can be interpolated by this linear test. The eigenvector produced need not carry the partitions on subsequent branches. [Actual transport of the partitions](TRANSITIONS.md) meets an obstruction. This is where the condition on whole permutations matters.

## Up to 91 leaves in arbitrary positions

In fact **either** eigenspace has minimum nonzero support at least 92, with no root restriction on the support in this distance statement. To see this take its actual support, of size $h\le91$, as the missing set in [the incidence argument](NINETY-ONE.md#step-2-real-incidence-space). At every outside vertex the sum of its neighbors' values is zero in the field, so no column of $B$ has size one. The budget (2) applies, forcing $h\ge58$. Identify $a\bmod71$ with $a/71$ modulo one additively. Every nonzero residue now has order 71 and none is a half.

Use the [opposite-residue counts](NINETY-ONE.md#step-3-count-opposite-fractional-residues) with $f=h$, the largest class size $s$, $t=h-s$ and $r=s/2$. If $s=1$ there are no opposites and (3) already costs at least $56h$. Otherwise the average internal degree $v$ on this class satisfies
$$
 v\ge a=\max\{(115-h-r)/2,\ 57-t-r-(s-1-r)/70\}.
$$
Use the larger of the basic cost $s(56-r+(v-1)^2)$ minimized at $\max(1,a)$ and the [signed triple cost](NINETY-ONE.md#step-4-the-sign-of-a-triple-matters) minimized at $\max(3/2,a)$. Outside, use mean opposite bound $r_0=\min(t,s)/2$, giving cost at least $t(56-r_0+\max(0,(115-h-r_0)/2-1)^2)$. These inequalities use no norm assumption on a missing column. In all 2,499 integer cases $58\le h\le91,\ 2\le s\le h$ the excess over $h(h-58)$ is at least $307/16$. This contradiction proves the distance statement. The same restriction argument at the root then gives interpolation for either eigenspace on up to 91 leaves.

**FINITE-EXACT.** Run `python3 -B check_71.py` for the [rational bounds and field checks](check_71.out). The inequalities cease to certify a positive excess at 92. No vector of support 92 or graph is asserted.
