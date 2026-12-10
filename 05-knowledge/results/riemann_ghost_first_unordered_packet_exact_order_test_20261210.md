# The first unordered ghost packet has a closed cyclotomic-order criterion

Let \(Q=p^f\), and let \(b_1,\ldots,b_k\) be a nonempty finite list of missing indices in the [ghost special-fiber model](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74). A multiset of exactly \(p\) roots over \(\overline{\mathbf F}_p\) must satisfy the missing-axis equations \(\sum_i z_i^{b_j a}=0\) for each \(j\) and all positive \(a\). Ask for the multiset, not each root, to be rational over \(\mathbf F_Q\), and for \(G_r=\sum_i z_i^r\ne0\). Put \(g=(\gcd_j b_j)_{p'}\).

**Exact criterion.** For some prime \(q\mid g\) with \(j=1+v_q(r)\le v_q(g)\),
\[
\operatorname{ord}_{q^j}(Q)\le p.
\]
Thus the finite affine orbit-and-trace search at the first packet has a closed order test; no trace search is needed for existence.

## The first packet has a rational anchor even when its roots do not split

For one missing index \(b\), group roots by their nonzero \(b\)-th powers. The missing equations force the multiplicity of every nonzero group to vanish modulo \(p\): use a Vandermonde on the distinct nonzero group values and the equations with exponents from 1 through the number of groups. Since the budget is exactly \(p\), if there is any nonzero root then there is just one group, with multiplicity \(p\). Thus a nonzero ghost requires all roots nonzero and in one coset \(z\mu_g\), and conversely every \(p\)-root multiset on such a coset obeys the missing equations.

Frobenius-stability of the multiset implies stability of its containing coset: \(z^Q=z\zeta^c\) for a primitive \(g\)-th root \(\zeta\), and the exponent labels transform by \(x\mapsto Qx+c\) modulo \(g\). Write the \(p\) labels with multiplicity as \(x_i\). Their average
\[
x_* = p^{-1}\sum_{i=1}^p x_i \pmod g
\]
is well defined because \(p\) is invertible modulo \(g\). The affine transformation fixes \(x_*\), as seen by summing its action on the multiset. Thus \(z\zeta^{x_*}\) lies in \(\mathbf F_Q^\times\). Reanchor the coset at this point, which need not itself be an original root. Frobenius now simply raises the ratios in \(\mu_g\) to \(Q\).

If every ratio had order dividing \(r\), the ghost would be \(p\) times the anchor's \(r\)-th power, hence zero. Consequently in a nonzero packet there is at least one ratio with order \(d\mid g\), \(d\nmid r\). Its orbit length \(\operatorname{ord}_{d}(Q)\) is at most \(p\). Some prime power \(q^{1+v_q(r)}\) divides \(d\), and its order divides that orbit length, proving necessity.

## Nonzero traces exist as soon as one clock fits

Conversely assume the criterion, and put \(h=q^j\). On \(\mu_h\), every \(Q\)-orbit has length at most \(p\). Since \(h\nmid r\), 
\[
\sum_{\xi\in\mu_h}(\xi^r-1)=-h\ne0
\]
in characteristic \(p\). Hence there is one \(Q\)-orbit of size \(d\le p\) on which this sum is nonzero. Use that orbit once, and add \(p-d\) copies of 1. The multiset is rational, all its missing powers equal 1, and its ghost equals that nonzero orbit sum. This also gives a witness without solving any integer multiplicity system.

## Exact extension degrees

For a candidate power \(q^j\) above let \(L_q=\operatorname{ord}_{q^j}(p)\). The allowable extension degrees \(f\) are the union, over these candidates and divisors \(s\mid L_q\) with \(s\le p\), of all multiples of \(L_q/s\): use \(\operatorname{ord}_{q^j}(p^f)=L_q/\gcd(L_q,f)\). The minimal degree is obtained by taking the largest such \(s\) for each \(q\) and then the minimum over \(q\). For split roots the criterion instead demands order one.

For \(p=2\), order at most two amounts to \(q^j\mid Q-1\) or \(q^j\mid Q+1\) (the modulus \(q^j\) is an odd prime power). This is the fixed/swapped-pair test. For \(p=3,\ g=7,\ r=1\), the least unordered extension degree is two, whereas split roots first work in degree six. The argument applies to the first packet of size \(p\); larger packets can occupy multiple cosets and are not classified here.
