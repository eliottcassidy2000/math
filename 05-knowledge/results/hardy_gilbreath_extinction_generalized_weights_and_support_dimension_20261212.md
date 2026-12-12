# How many independent Gilbreath patterns can disappear on the same sites?

In a ternary row, take a zero run of length \(n\) bracketed by ones. It can carry height-two marks, represented by a bit vector. Let \(C(n,t)\) be the vectors whose marks are all gone by depth \(t\), without any intervening deletions. [The extinction code](https://github.com/eliottcassidy2000/math/blob/fb773fa0cd3f837cd8d6a86aea06a2473344f558/05-knowledge/results/hardy_gilbreath_sparse_marks_exact_minimum_distance_20261212.md) is the span of the first \(t\) binary Pascal columns on \(n\) sites. Here is a joint, rather than one-vector, version:

* Given any allowed set of mark sites \(S\), the dimension of \(C(n,t)\) supported entirely on \(S\) can be computed in \(O(n)\) arithmetic work. The count of such configurations is two to that dimension, including the zero configuration.
* The smallest number of sites supporting \(r\) independent patterns that all disappear by time \(t\) is exactly the smallest union of the supports of \(r\) distinct columns among the first \(t\). This extends to finite-field Pascal evaluation on arbitrary digitwise downsets. At dyadic \(t\mid n\) with \(t\) a power of two, the answer is exactly \(rn/t\).

The first tests *fixed* sites; the second optimizes them. Neither result assumes that the actual prime triangle has reached a ternary row, or allows timed deletions after setting the marks. The distinction is also different from a weighted enumerator: that counts words, whereas the dimension below describes every pattern invisible on the complement.

## Exact dimension on a prescribed site set

Write \(D(n,t,S)=\dim\{h\in C(n,t):\operatorname{supp}(h)\subseteq S\}\). The base values are \(D(n,0,S)=0\) and \(D(n,n,S)=|S|\). Split \(n=P+s\) with \(P\) the largest power of two strictly below \(n\). Split \(S\) into allowed low sites \(L\subseteq[0,P)\) and allowed high sites \(H\subseteq[0,s)\), indexing the high sites after subtracting \(P\). Define \(L_{\rm un}=L\cap[s,P)\), \(L_{\rm pair}=L\cap[0,s)\). Then
\[
\begin{aligned}
 D(n,t,S)&=D(P,t,L_{\rm un}\cup(L_{\rm pair}\cap H)), &&t\le P;\\
 D(n,t,S)&=|L_{\rm un}|+|L_{\rm pair}\cap H|
       +D(s,t-P,L_{\rm pair}\cup H), &&t>P.
\end{aligned}
\]

Indeed \(t\le P\) gives repeated pairs \((u_i,u_i)\): both positions have to be allowed before their shared bit may be nonzero. For \(t>P\) the low word \(u\) is arbitrary, and a pair has values \((u_i,u_i+v_i)\) where \(v\in C(s,t-P)\). A pair with neither position allowed forces \(v_i=0\); a pair with one allowed determines \(u_i\) from \(v_i\) but places no constraint on \(v_i\); a pair with both allowed gives one additional free dimension. Unpaired allowed sites are free. Both cases recurse only once; the size halves within at most two steps (a recurse to \(P\) reaches a power-of-two length), so the work is linear.

## Joint support minimum: a multicolumn footprint proof

Let \(D\) be any downward-closed digit set in the base-\(p\) cube and choose any allowed digit-binomial columns among the points of \(D\). Their evaluations are independent: in numeric order the full square evaluation matrix on \(D\) is lower triangular with diagonal ones. For \(j\in D\), write \(\uparrow_D j=\{i\in D:i_\nu\ge j_\nu\ \forall\nu\}\). We prove the generalized support formula
\[
 \min_{\dim W=r}|\operatorname{supp} W|
   =\min_{\substack{J\text{ allowed}\\ |J|=r}} \left|\bigcup_{j\in J}\uparrow_D j\right| .
\]
This is the digit-downset version of the footprint approach to [generalized Hamming weights of Cartesian codes](https://arxiv.org/abs/1706.02114).

Choose an echelon basis of \(W\) in the allowed binomial coefficient basis, with distinct largest indices \(j\) (numeric order equals lexicographic order from high digit to low). The ordinary polynomial basis has the same leading indices, since each binomial monomial is triangular with nonzero leading coefficient. For each \(i\in\bigcup_j \uparrow_D j\), choose one basis element \(f_j\) with \(i\ge j\) digitwise and multiply by the ordinary monomial with exponent \(i-j\). The resulting evaluation still vanishes off \(\operatorname{supp} W\). Its leading exponent on \(D\) is exactly \(i\): all exponents can first be reduced with \(x_\nu^p=x_\nu\) as functions on the digit set. This only lowers exponents; the proposed leading exponent \(i\) needs no reduction. On rewriting in binomial monomials, all indices outside \(D\) vanish on \(D\), and the leading index \(i\in D\) remains. Thus we obtain independent vectors indexed by the entire upward union, all supported on \(\operatorname{supp} W\). Their dimension cannot exceed its cardinality. Conversely the pure columns indexed by any \(J\) realize their upward union exactly.

For binary \(D=[0,n)\) and the first \(t\) allowed columns this is the asserted Gilbreath formula. If \(t\) is dyadic and divides \(n\), the code consists of \(n/t\) repeats of an arbitrary length-\(t\) word. Any \(r\)-dimensional subspace must use at least \(r\) residue positions and can use exactly \(r\), giving the closed form. At odd \(p\) this is a Pascal comparison theorem, not an unconditional linearization of absolute differences.

The prescribed-support recursion was checked against direct rank in 40,962 instances through \(n=11\); all 286 generalized weights over those lengths were checked against both support-rank minimization and the pure-column formula.
