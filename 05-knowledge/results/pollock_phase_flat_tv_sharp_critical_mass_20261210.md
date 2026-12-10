# Flat Pollock phase laws lose exactly the critical-box mass to first order

**PROVED, local.** Let \(h=4\) or \(5\), \(p\ge5\), \(f(x)=4x^3-x\), and fix a target \(T\in\mathbb Z_p\). Write \(U_e\) for the uniform measure on the compatible \(h\)-tuples modulo \(p^e\), and \(L_e\) for the reduction of the normalized \(p\)-adic solution measure. Let \(b\) be the number of fully critical compatible first-digit boxes whose unique critical-value sum \(C\) agrees with \(T\bmod p^2\). If \(b>0\), then, uniformly in depth \(e\ge1\) and in \(T\),
\[
 d_{\rm TV}(U_e,L_e)=b\,p^{2-h}\bigl(1+O(p^{-1})\bigr).
\]
Thus the powers in the [large-prime uniformization bound](pollock_phase_uniformity_tail_cauchy_20261210.md) are sharp in both arities. At depths at least two the discrepancy is caused, to first order, by finite-compatible tuples that cannot lift even one more digit. This is a statement about local models, not four-variable minor arcs.

## Counts in a first-digit box

Let \(A\) be the number of regular first-digit solutions, so \(A=p^{h-1}(1+O(p^{-1}))\) by the cubic complete-sum count. Each such box has exactly \(p^{(h-1)(e-1)}\) compatible tuples at depth \(e\), and all lift equally. There are at most \(2^h\) fully critical first-digit boxes. In such a box write \(x_i=\alpha_i+p y_i\) around the unique critical points. The [quadratic normal form](pollock_regular_composite_phase_collatz_20261210.md#the-excluded-singular-strata-have-an-exact-local-normal-form) turns the equation into \(C+p^2Q(z)=T\), with \(Q\) unimodular and changes of coordinates bijective modulo every depth. Only the \(b\) indicated boxes survive to depth two.

For one surviving box, let \(C_j\) be the number of solutions to \(Q(z)=(T-C)/p^2\bmod p^j\), with \(C_0=1\). Uniformly in \(j\), \(C_j=p^{(h-1)j}(1+O(p^{-1}))\). The depth-one estimate follows from the quadratic Gauss bound, since the nontrivial numerator contribution is \(O(p^{h/2})\) and \(h\ge4\). For higher depths, the nonsingular residues contribute their normalized depth-one count; the zero residue, if allowed, contributes at most \(p^{2-h}\) times the normalized count two levels earlier. The geometric recursion gives the estimate, with the limiting normalized count satisfying the same bound.

At depth \(e\ge2\), a surviving critical box contributes \(p^h C_{e-2}\) finite-compatible tuples. Its mass relative to a regular first-digit box is \(p(1+O(p^{-1}))\) under \(U_e\); taking the limit in this ratio gives the same estimate under \(L_e\), at every reduction depth. Thus the total critical mass of either law at \(e\ge2\) is \(b p^{2-h}(1+O(p^{-1}))\), and their conditional laws on regular first-digit boxes are identical. The latter fact gives the desired upper bound (TV is at most the larger of the two critical masses).

## A matching nonliftable event

A critical tuple at depth \(e\ge2\) is fixed modulo \(p^{e+1}\) as far as the sum is concerned: every derivative is divisible by \(p\), so changing each entry by a multiple of \(p^e\) cannot change the next target digit. In the quadratic coordinates that next-digit test is precisely \(Q(z)=(T-C)/p^2\bmod p^{e-1}\). Among the \(p^h C_{e-2}\) compatible tuples of a surviving box, exactly \(C_{e-1}\) pass this test, since \(z\) is specified modulo \(p^{e-1}\). Their proportion is \(p^{-1}(1+O(p^{-1}))\). The complementary event therefore has flat mass \(b p^{2-h}(1+O(p^{-1}))\) and \(L_e\)-mass zero. This proves the lower bound.

At depth one the flat critical mass is only \(O(p^{1-h})\), whereas the limiting measure already assigns mass \(b p^{2-h}(1+O(p^{-1}))\). Testing the critical locus yields the same first-order lower bound when \(b>0\). If \(b=0\), the laws agree exactly for \(e\ge2\); at depth one their discrepancy is exactly the flat mass of the critical first-digit boxes.

For a sharp family, at any prime with a critical root \(\alpha\) take \(T\equiv h f(\alpha)\bmod p^2\). The all-\(\alpha\) box guarantees \(b\ge1\); for targets \(T=3N\) this prescribes an ordinary congruence class because \(p\ge5\). In particular the \(\asymp p^{2-h}\) loss comes from surviving critical boxes, not only from dead boxes at a single fixed modulus.


## Exact first-order target averages

Suppose \(f'\) has two roots mod \(p\). Average over \(T\bmod p^2\), with bounds uniform in any more precise digits of \(T\). The sum of \(b(T)\) over all target classes is exactly \(2^h\), since each signed critical box has one critical value mod \(p^2\); collisions of critical values are counted with their multiplicities. Therefore at every \(e\ge2\) the average TV is
\[
 2^h p^{-h}\bigl(1+O(p^{-1})\bigr).
\]
At \(e=1\) there is a second contribution of the same size from critical vectors compatible mod \(p\) on target classes with \(b=0\). To see this, let \(b_1(T)\) be the number of critical boxes compatible mod \(p\) alone. Its sum over \(T\bmod p^2\) is \(p\,2^h\). Excluding targets with \(b>0\) reduces this by only \(O_h(1)\), since there are at most \(2^h\) such target classes and \(b_1\le2^h\). On the retained classes the exact discrepancy is \(b_1/(A+b_1)\), giving another \(2^h p^{-h}(1+O(p^{-1}))\) on average. Thus the leading average at depth one is \(2^{h+1}p^{-h}\), not \(2^h p^{-h}\). When \(f'\) has no roots mod \(p\), both averages are zero. Since 3 is a unit here, averaging \(N\) with \(T=3N\) gives the same constants.
