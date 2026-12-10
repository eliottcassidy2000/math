# Scheduling Brauer linkage gives uniform Hodge defect bounds at every rank

In the setting of [Nemenyi's torsion filtration theorem](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca), write the \(p\)-primary part of the fixed Brauer span as
\[
 B_p\simeq\bigoplus_{i=1}^{r_p}\mathbb Z/p^{a_i}\mathbb Z,\qquad a_1\ge\cdots\ge a_{r_p}>0 .
\]
Set \(g_2=3,\ g_3=2\), and \(g_p=1\) for \(p\ge5\). Then the \(p\)-primary integral Hodge defect for **every** product of smooth Severi–Brauer schemes with classes in \(B\), in **every** codimension, is killed by
\[
 p^{\,\left\lceil g_p^{-1}\sum_{i>g_p}a_i\right\rceil}.
\]
This is an upper bound, not a claim that the exact annihilator equals this expression. For example, for three equal \(3^a\)-order independent generators the bound is \(3^{\lceil a/2\rceil}\), better than splitting a fixed pair and singleton in succession. For four \(2^a\)-generators it is \(2^{\lceil a/3\rceil}\).

## Allow the linkage batches to change

Over a complex surface function field, and all its finite extensions, a set of at most \(g_p\) classes of order \(p\) admits a common splitting extension of degree dividing \(p\). For \(g_p=1\) this follows from the surface period–index theorem. For \(p=2\) use the [triple linkage theorem](https://arxiv.org/abs/1706.04929), as in Nemenyi's proof. For \(p=3\) use [Parmenides's pair matching argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796927745711069): equality of the quadratic and cubic reduced characteristic coefficients on two trace-zero spaces uses 16 variables. After taking them to be sections on a projective surface and clearing fixed poles, the two equations cost asymptotically \(4+9=13\) scalar constraints per dimension of the input section space. Thus they have a simultaneous nonzero solution over the function field. In division algebras zero on one side would make the other element nilpotent; any nonzero trace-zero element is nonscalar and has irreducible degree-three characteristic polynomial. The common polynomial therefore gives a shared cubic subfield. If some classes have already split they can simply be omitted.

For a \(p\)-primary group with independent generator orders \(p^{b_i}\), let \(S_b=\sum b_i\), \(B_b=\max b_i\), and \(g=g_p\). There is a splitting tower of degree dividing
\[
 p^T,\qquad T=\max\{B_b,\lceil S_b/g\rceil\}.
\]
Allocate \(b_i\) slots to generator \(i\), listing its slots consecutively and then passing to the next generator. Assign the slots to the \(T\) rounds cyclically. Since \(b_i\le T\), a generator never appears twice in a round; since \(S_b\le gT\), no round contains more than \(g\) generators. In a round, for each still-nonsplit assigned class of current order \(p^b\), take its top order-\(p\) multiple. Link these classes over the current finite extension. The next extension has degree dividing \(p\) and lowers each assigned surviving exponent by at least one. An already vanished class takes an empty slot. At the end every original class has split. Thus the lattice bound is a realizable field tower, not a count of putative independent drops.

## Apply the schedule to each torsion layer

For \(B[p^j]\) the generator exponents are \(\min(a_i,j)\). The construction gives
\[
 v_p(I(B[p^j]))-j
 \le \max\!\left(0,\left\lceil\frac{\sum_i\min(a_i,j)-g_pj}{g_p}\right\rceil\right).
\]
The first \(g_p\) terms in the sum contribute at most \(g_pj\), while all later ones contribute at most \(\sum_{i>g_p}a_i\). This elementary bound on the scheduling expression is optimal over \(j\) itself (when \(r_p\ge g_p\), take \(j=a_{g_p}\)); the actual index can be smaller. Nemenyi's defect theorem gives the claimed annihilator. In particular the known zero-defect ranges at each prime are recovered, while larger ranks retain an explicit bound even with arbitrarily unequal generator orders. No claim about ordinary rational Hodge or simultaneous degree-\(p\) linkage beyond the stated batch sizes is used.
