# Exact hidden-inertia prime budgets from punctured simplex codes

In the [square-cut inertia model](https://github.com/eliottcassidy2000/math/commit/57933088), hiding \(s\) nonzero \(p\)-primary factors from all \(t\)-mark independence tests costs exactly \(s+n_p(s,d)\) marked primes, \(d=t+1\). Here \(n_p(s,d)\) is the shortest length of a linear \(p\)-ary code of dimension \(s\) with minimum distance at least \(d\).

Two explicit evaluations are:
1. For arbitrary \(p,s\), put \(A=\lceil d/p^{s-1}\rceil\), and write \(A p^{s-1}-d=\sum_{j=0}^{s-2} c_jp^j\) in base \(p\). If \(A\ge\sum_j c_j\), the exact budget is
\[
 s+\sum_{i=0}^{s-1}\lceil d/p^i\rceil .
\]
In particular this formula holds for all sufficiently large \(t\) at every fixed \(p,s\), with the explicit sufficient condition \(A\ge(p-1)(s-1)\).
2. For **three ternary hidden factors**, the budget is \(3+d+\lceil d/3\rceil+\lceil d/9\rceil\) at every distance except \(d=3\). At \(d=3\) the budget is **nine**, rather than eight. The statement is independent of the positive depths of the hidden factors, within the allowed phase exponent.

## General sufficiently large distances

A dimension-\(s\) \(p\)-ary simplex block uses one projective representative for every one-dimensional subspace of \(\mathbf F_p^s\). Its length is \(L=(p^s-1)/(p-1)\), and every nonzero word has weight \(p^{s-1}\). Start with \(A\) copies. For each \(j\), use \(c_j\) distinct copies to delete all projective columns of one \((j+1)\)-dimensional subspace. This is the [Solomon–Stiffler puncturing mechanism](https://www.sciencedirect.com/science/article/pii/S001999586590080X). On that subspace a linear form is either zero or has constant word weight \(p^j\). Thus the total loss of weight is at most \(\sum_j c_jp^j\), and no nonzero form becomes zero because the residual minimum is at least \(d>0\). The new length is
\[
 A L-\sum_j c_j(1+p+\cdots+p^j)
 =A L-\sum_{i=0}^{s-1}\lfloor (A p^{s-1}-d)/p^i\rfloor
 =\sum_{i=0}^{s-1}\lceil d/p^i\rceil .
\]
The Griesmer lower bound is exact at that length. One quick proof of the bound: puncture the support of a minimum word of weight \(d_0\). In any coset modulo that word, averaging the multiples added on its support gives a representative with at most \(\lfloor(p-1)d_0/p\rfloor\) nonzero positions there. The residual loses exactly one dimension and has distance at least \(\lceil d_0/p\rceil\); induction on dimension gives the bound. Transporting the length through the cut construction gives the prime count.

## Every distance for three ternary factors

The ternary projective plane simplex has length 13 and distance 9, so appending this block increases the length by 13 and distance by 9, exactly the change of the Griesmer expression. Use representatives \(r=1,\ldots,9\) of the distance modulo 9.

* For \(r=1,2\), the identity and a single parity check give lengths 3 and 4.
* For \(r=4,5,6\), delete respectively 6, 5 or 4 distinct columns from the simplex, always including a full projective line. The deleted set meets every projective line (each is the zero-set of some nonzero form), so its number of nonzero entries is at most 5, 4 or 3. This attains the required lengths 7, 8 and 9.
* For \(r=7,8,9\), delete any 2, 1 or 0 columns, giving lengths 11, 12 and 13.
* At \(d=3\), length 5 would require a rank-two parity-check matrix with five nonzero pairwise nonproportional columns. The ternary projective line has only four points, so length 5 is impossible. A rank-three parity check with six distinct projective columns including a basis gives a length-six code of dimension three and distance at least 3.
* For \(d=9a+3\), \(a\ge1\), take \(a+1\) copies of the simplex and delete one full line from each of two copies. A line costs at most 3 nonzeros, so the distance is at least \(9(a+1)-6\); the length \(13(a+1)-8=13a+5\) attains Griesmer. This is why the isolated \(d=3\) penalty does not recur periodically.

The old [projective coordinate budget](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6) led to reading columns as points, and the [affine phase digit calculation](https://github.com/eliottcassidy2000/math/commit/8d21f515e049f9589a7ae55cbbac5ba8a01f0fcb) suggested keeping the base-\(p\) digits of the deletion budget rather than using a coarse puncture count.
