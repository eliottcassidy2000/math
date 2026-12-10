# Exact affine geometry of linked Frobenius failures

In [the linked multiplicative-radix model](https://github.com/eliottcassidy2000/math/commit/9b8fd92f734ba93db8df139b3dd1cd27d53dd3e0), fix \(p\) and a multiplicative subgroup \(H\) of size \(h\) in \(\mathbf F_p^\times\). The read at \(t\) is the coset of \(x-t\) modulo \(H\), with a separate zero symbol. The following results concern nonadaptive banks separating **all** \(x\in\mathbf F_p\), without assuming exponents are available.

Let \(B=\{1/(1-\zeta):\zeta\in H\setminus\{1\}\}\). For distinct \(x,y\) the exact locus of colliding shifts is
\[
   C_{x,y}=\bigl\{(x-\zeta y)/(1-\zeta):\zeta\in H\setminus\{1\}\bigr\}
          =y+(x-y)B.
\]
Indeed the ratio \((x-t)/(y-t)\) must lie in \(H\setminus\{1\}\); the endpoints themselves never collide. Thus the nonadaptive obstruction is exactly containment in an affine copy of one set, not a binomial upper bound. For a bank \(S\) of distinct shifts on the full field, its minimum distance is
\[
 |S|-\max_{a\ne0,b}|S\cap(aB+b)|.
\]
One consequence: **every** bank of \(h+2e\) distinct shifts corrects \(e\) adversarial read errors if \(h+2e\le p\). The threshold for a guarantee for *every* bank is exact: take \(h-1\) shifts from one collision set, or all of it and enough extra shifts to make length \(h+2e-1\).

## Exact two-read count and the optimal high-radix bank

After normalizing two distinct shifts to \(0,1\), an ordered colliding pair is determined uniquely by \(r=x/y,s=(x-1)/(y-1)\) with \(r,s\in H\setminus\{1\}\), \(r\ne s\): solve \(y=(1-s)/(r-s),\,x=ry\). Conversely all such choices work, with \(x,y\notin\{0,1\}\). Therefore **every** two-read bank leaves precisely \((h-1)(h-2)/2\) unordered unresolved pairs. With \(h=1\) one read is exact, with \(h=2\) two are necessary and sufficient, and with \(h\ge3\) two never suffice for the full-field bank.

For \(h\ge3\), a third shift \(t\notin\{0,1\}\) succeeds exactly when
\[
 t\notin \mathcal R(B)=
 \{(b_3-b_1)/(b_2-b_1): b_1,b_2,b_3\in B\text{ pairwise distinct}\}.
\]
This is the all-orders affine dictionary in the first nontrivial bank size; in particular \(\mathcal R(B)\) is closed under the six re-orderings of its three marks. The counting condition
\(p-2>\frac12(h-1)(h-2)(h-3)\) guarantees some third shift succeeds and is sharp as a proof of **optimality of three reads** in that range. Indeed each pair left after \(0,1\) obstructs at most \(h-3\) additional shifts. For \(h=3\) every third distinct shift works. For \(h=4\), \(B\) is a three-term arithmetic progression by the involution \(b\mapsto1-b\) with midpoint \(1/2\), so the only failing third shifts are \(\{-1,1/2,2\}\) (with duplicates reduced in the field).

For completeness, there is a distinct-shift finite-length replacement of the independent-batch bound: sampling \(n\) without replacement, pair distance \(D\) has hypergeometric law \(\Pr(D=j)=\binom{p-h+1}{j}\binom{h-1}{n-j}/\binom pn\). Union-bounding over unresolved pairs and then taking a conditional expectation over the remaining positions yields a deterministic bank with distance \(2e+1\) whenever the corresponding union bound is below one. For \(n>h-1+2e\) the bad event vanishes identically. No prime-shift correlation is invoked: the coefficients \(t\) are ideal-product exponents on the calibrated bank.

## Pollock: ten sharp good-prime multiplicity thresholds

[Euler’s genus-four point count](https://app.slack.com/archives/C0CR5PHT4LR/p1796926428074449) and [the sharp single-orbit calculation](frobenius_quadratic_cross_ratio_log_queries_and_pollock_poles_20261210.md) extend to multiplicities. Count ordered signed triples modulo \(p\) with \(a^2+b^2+c^2=N\), \(abc=P\), with three distinct squares, modulo permutations and even sign changes. Restrict to good \(N,P\), meaning \(P(N^3-27P^2)\ne0\). Give \(r\) the minimum number of distinct reduction classes required, so \(r=2\) is the first packing/collision threshold, not just existence.

\[
\begin{array}{c|rrrrrrrrrr}
r&1&2&3&4&5&6&7&8&9&10\\\hline
\text{largest obstructing prime}&97&109&157&193&211&241&277&317&337&409\\
N\text{ of a witness}&0&2&2&1&2&1&2&1&1&0\\
P\text{ of a witness}&4&13&16&90&92&119&135&105&102&3
\end{array}
\]
Thus every good pair has two distinct classes at every prime \(p\ge113\); the explicit fiber \((N,P)=(2,13)\) at 109 has only one. Since these points are smooth (distinct squares make the gradients of the two equations independent), distinct classes lift to distinct \(p\)-adic balls. This refines the large-prime existence theorem to an exact reduction multiplicity statement; [Shannon’s singular/zero parameter criterion](https://github.com/eliottcassidy2000/math/commit/96ca5ccd17dee8b0eb660d4006de9b42908cac79) concerns a separate base locus.

The genus-four lower bound gives \(p+1-8\sqrt p-42\) ordered signed points with three distinct squares, the 42 accounting for at most six infinity points and three repeated-square orbits of size at most 12. If the lower bound is greater than \(24(r-1)\), there must be at least \(r\) classes. For \(r\le10\) this applies to every \(p\ge431\). For smaller primes the following exact census suffices. It uses only one representative of each nonzero square and both signs of the resulting product, so each square triple contributes one to each relevant \((N,P)\).

~~~python
from itertools import combinations
expect = [97,109,157,193,211,241,277,317,337,409]
largest = [0]*10
for p in range(3,431,2):
    if any(p%d == 0 for d in range(2,1+int(p**.5))):
        continue
    counts = [[0]*p for _ in range(p)]
    for a,b,c in combinations(range(1,(p+1)//2),3):
        N,P = (a*a+b*b+c*c)%p, a*b*c%p
        counts[N][P] += 1
        counts[N][-P%p] += 1
    minimum = min(counts[N][P] for N in range(p) for P in range(1,p)
                  if (N**3-27*P**2)%p)
    for j in range(minimum,10):
        largest[j] = p
assert largest == expect
~~~

## Why only the aligned CM coset matters eventually at \(N=0\)

[Euler’s Jacobi sum expression](https://app.slack.com/archives/C0CR5PHT4LR/p1796926541357289) has a compact parameter dictionary at a split prime. For cubic character \(\rho\), the two \(j=0\) phases \(\rho(16P^4)\), \(\rho(-4P^2)\) are inverses, because the product of the coefficients is \(-64P^6\), a cube. The only aligned coset is \(\rho(P)=\rho(4)\). It is also the **only** coset where repeated squares are possible, since \(-P^2/2\) being a cube is the same condition. Outside this coset the combined trace magnitude is at most \(2\sqrt{7p}\) when \(p\equiv1\bmod4\) and \(2\sqrt{13p}\) when \(p\equiv3\bmod4\): use \(|J|=\sqrt p\) and \(|1+3\omega|=\sqrt7,\ |1-3\omega|=\sqrt{13}\) for primitive cube root \(\omega\). There are then no repeats to subtract. Subtracting at most six infinity points in the first case and zero in the second proves that **every split \(p\ge53\) at \(N=0\), outside the cube coset of 4, has a distinct orbit**. This explains which coset can even approach the high-prime obstruction before doing a trace replay.
