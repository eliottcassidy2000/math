# Currying Euler factors: ternary digits, Zeckendorf tails, and period doubling

2026-12-09. **PROVED:** exact ordinary Zeckendorf prefix factors as shifted Beatty series; a bivariate local functional equation for the marked ternary Jacobsthal decoder; a period-doubling diagonal with an exact natural boundary; and a two-term counting law for its Euler product. This does not identify additive digit transport with prime factorization, or give a new proof of RH or Chan–Pak.

Inheritance: [curried packet tower HYP-3002](../../05-knowledge/hypotheses/HYP-3002-lrc14-curried-packet-functional-tower.md), [Zeckendorf/Ferrers marked carries](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), [the typed Jacobsthal decoder and physical conflict-path obstruction](session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md), [Fibonacci selectors in the micro/macro atlas](micro_macro_descent_atlas_20261205/ZECKENDORF-SELECTORS-PROJECTIVE-FOUR-AND-MATHIEU-PALETTES.md), [Fibonacci returns under an Euler law](fibonacci_euler_return_threshold_20261205/README.md), [Euler density versus finite itinerary](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md), [the signed cubic on prime-power rows](rh_cubic_tournament_and_signed_square_hinge_20261209.md), and [the twelve-clock quotient](aliquot_220_820_log_zeta_twelve_clock_20261209.md). Here the two separate coordinates are **prime** and **digit position inside its exponent**.

## 1. Unmarked Euler factors telescope; marked sections need not

For \(x=p^{-s}\), write \(e=v_p(n)\). Base three has exactly independent place choices:
\[
 \prod_{j=0}^{m-1}(1+x^{3^j}+x^{2\,3^j})
 =\sum_{0\le e<3^m}x^e=\frac{1-x^{3^m}}{1-x}.
\]
Thus in \(\Re s>1\) the global cutoff is \(\zeta(s)/\zeta(3^m s)\), with the analogous single-stage \(\zeta(s)=\zeta(3s)\prod_p(1+p^{-s}+p^{-2s})\). A fixed lower word of length \(m\), of value \(c\), leaves exactly \(x^c/(1-x^{3^m})\). Under the geometric exponent law \((1-x)x^e\) for \(0<x<1\), these base-three digits really are independent, with weights proportional to \(x^{u\,3^j}\), \(u=0,1,2\). Independence across prime coordinates is a separate Euler/CRT fact.

With ordinary Zeckendorf \(F_2=1,F_3=2\), the legal words on indices \(2,\ldots,m+1\) likewise represent exactly \(0\le e<F_{m+2}\), hence have cutoff Euler product \(\zeta(s)/\zeta(F_{m+2}s)\). However the transfer before forgetting marks is a **two-state** system. If index \(j\) has active weight \(w_j\), its continuation vector updates by
\(\begin{pmatrix}1&w_j\\1&0\end{pmatrix}\):
when unblocked one may skip or choose, and choosing blocks the next index. A blocked state may only skip. These states cannot be merged when future digit variables are kept: the one-place continuations are respectively \(1+w_j\) and \(1\). Thus the matching unmarked geometric quotients do not make the local Euler factors rankwise independent.

## 2. Curry an ordinary Zeckendorf carry: the exact residual is Beatty

Let \(S(e)\) increase every index of the canonical Zeckendorf support by one. Binet gives \(F_{j+1}-\varphi F_j=(-1)^j\varphi^{-j}\). Summing this over a finite support gives
\(-\varphi^{-2}<S(e)-\varphi e<\varphi^{-1}\) by bounding the odd and even geometric tails. Thus
\[
 S(e)=\lfloor(e+1)\varphi\rfloor-1,\qquad
 S^\ell(e)=F_\ell S(e)+F_{\ell-1}e\quad(\ell\ge1).
\]
The second identity follows on each marked Fibonacci tile; \(S^0\) is the identity.

Fix a legal word in the lowest \(m\) places (indices \(2,\ldots,m+1\)), with value \(c\) and last bit \(b\). The remaining **full** exponent set is
\[
 c+S^{m+b}(\mathbb N_0),\qquad
 x^c B_{m+b}(x),\qquad B_\ell(x)=\sum_{e\ge0}x^{S^\ell(e)}.
\]
If the last bit is 1, exactly one more place is forbidden. Thus the ordinary prefix has a shifted Beatty residual, not a congruence progression. Holding a prefix fixed and returning its continuation function is the useful currying here. The exact local recursion is
\[
 B_\ell(x)= B_{\ell+1}(x)+x^{F_{\ell+2}} B_{\ell+2}(x).
\]
It follows by skipping or choosing the lowest available place. A prefix cylinder has density \(\varphi^{-(m+b)}\) in exponent space, by \(S^\ell(e)=\varphi^\ell e+O_\ell(1)\). Equivalently \((1-x)B_\ell(x)\to\varphi^{-\ell}\) as \(x\uparrow1\). In this limiting read the free-at-next-position split is \(\varphi^{-1}\) versus \(\varphi^{-2}\); it still has a compulsory zero after a choice. For actual integers and a fixed prime \(p\), the factor appended to \(\zeta(s)\) for requiring that prefix of \(v_p(n)\) is exactly \((1-p^{-s})p^{-cs} B_{m+b}(p^{-s})\). Finitely many prime requirements multiply, but their conditional digit laws are not ternary independent place laws.

## 3. A true ternary nonadjacent decoder and its marked endomorphism

Use the earlier \(0,A,B\) alphabet: either zero or one of two active colors, with adjacent active sites forbidden. Number places from \(j=0\) (least significant). For \(m\) sites put \(T_0=1,T_1=3,T_m=T_{m-1}+2T_{m-2}\), so
\[
 T_m=(2^{m+2}-(-1)^m)/3 .
\]
Pad by leading zeroes and rank lexicographically, with \(0<A<B\). In rank \(e\), an \(A\) at site \(j\) contributes \(T_j\) and a \(B\) contributes \(T_j+T_{j-1}=2^{j+1}\), using \(T_{-1}=1\) for the last site. This follows by skipping the earlier blocks in the exact \(T_{m-1},T_{m-2},T_{m-2}\) partition. The finite rank lists are initial contiguous intervals, hence the infinite rank is bijective with \(\mathbb N_0\).

Now mark \(\chi(e)=\sum_{j:A}(-1)^j\). Moving each digit up one site sends
\[
 (e,\chi)\longmapsto(2e+\chi,-\chi).
\]
This follows from \(T_{j+1}=2T_j+(-1)^j\) on A sites and exact doubling on B sites. In particular the rank is not simply multiplied by 2. Define
\(\mathcal L(x,z)=\sum_{e\ge0}x^e z^{\chi(e)}\). This is analytic in \(|x|<1,\ z\ne0\), as \(|\chi(e)|=O(\log(e+2))\), and satisfies the curried equation
\[
 \boxed{\quad
 \mathcal L(x,z)=\mathcal L(x^2,x/z)
             +(xz+x^2)\mathcal L(x^4,xz).
 \quad}
\]
A low zero shifts by one; a low A or B shifts by two with its compulsory zero, and adds respectively \((1,1)\) or \((2,0)\) to the state. Although \(\mathcal L(x,1)=1/(1-x)\), its continuations in this equation have \(z=x\), not \(z=1\). This is a genuine case where discarding the second argument **before** the recursion loses the arithmetic transport. It is separate from imposing the forbidden conflict path on a tournament.

## 4. The expanding diagonal is the period-doubling exponent set

Take the other evaluation \(u=(3e+\chi)/2\), an integer since \(e\equiv\chi\bmod2\). This diagonal doubles under shifting. Its digit weights are \(2^{j+1}\) for A and \(3\cdot2^j\) for B. Its image is exactly
\[
 \mathcal P=\{u\ge0:v_2(u+1)\ \text{is even}\}.
\]
The indicator is the complement of the usual [period-doubling word A096268](https://oeis.org/A096268), which marks odd valuation. Here it arose from the two-colored nonadjacency rank, not from identifying A and B with multiples of a single Jacobsthal place weight. For example, at place 1 the A and B ranks are 3 and 4, not 3 and 6.

Indeed the legal low-digit decomposition in this coordinate is the disjoint recursion
\(2\mathcal P\,\sqcup\,(2+4\mathcal P)\,\sqcup\,(3+4\mathcal P)\). The proposed set obeys this exactly: all evens are present, and membership of \(2v+1\) is the complement of membership of \(v\). Thus an even \(2v\) uses the first case when \(v\) is present, otherwise \(v=2w+1\) with \(w\) present and it uses the second case. An odd admitted \(u\) must be \(3+4w\) with \(w\) present. Recursion on \(u>0\) gives uniqueness. In fact rank order is preserved: the maximum value using \(m\) sites is \(2^{m+1}-1\) for odd \(m\), \(2^{m+1}-2\) for even \(m\), by the same no-adjacent recurrence. At a top site \(j\), this leaves the previous block below A's first value \(2^{j+1}\) and A's last value below B's first \(3\cdot2^j\). The initial values of \(u\) are \(0,2,3,4,6,8,10,11,12,\ldots\).

Write \(P(x)=\sum_{u\in\mathcal P}x^u\). There are two section formulas:
\[
 P(x)=\sum_{j\ge0}\frac{x^{4^j-1}}{1-x^{2\cdot4^j}}
      =\frac1{1-x}-xP(x^2).
\]
The first just fixes \(v_2(u+1)\); the second recurses on the last bit. The density is \(\sum_{j\ge0}2^{-2j-1}=2/3\). Consequently the leading Abel mass is \(2/3\). Iterating the second equation at \(x=t\omega\), for a primitive \(2^\ell\)-th root \(\omega\), gives
\[
 \lim_{t\uparrow1}(1-t)P(t\omega)
 =\frac{2\,(-1)^\ell\omega^{2^\ell-1}}{3\,2^\ell}.
\]
All intermediate rational terms have nonvanishing denominators, and only \(P(t^{2^\ell})\) sees the leading Abel mass. The limit is nonzero. The dyadic roots are dense, so this local factor has the unit circle as a natural boundary, by this direct proof. This is not a claim about the boundary of an infinite product of such factors.

## 5. The diagonal Euler product has two explicit arithmetic scales

Where the expressions initially converge, take the same marked Euler family
\[
 \mathfrak E(s,t)=\prod_p\mathcal L(p^{-s},p^{-t}).
\]
For instance \(\Re s-|\Re t|>1\) suffices by \(|\chi|\le e\). The two reads are
\[
 \mathfrak E(s,0)=\zeta(s),\qquad
 \mathfrak E(3s/2,s/2)=\prod_pP(p^{-s}).
\]
The second generates positive integers whose **every prime exponent** lies in \(\mathcal P\). Because \(P(x)=1+x^2+x^3+x^4+O(x^5)\),
\[
 \prod_pP(p^{-s})=\zeta(2s)\zeta(3s)R(s),\qquad
 R(s)=\prod_p (1-p^{-2s})(1-p^{-3s})P(p^{-s}).
\]
The Dirichlet coefficients of \(R\) are absolutely summable with weight \(n^{-\sigma}\) for \(\sigma>1/5\), since the local residual begins at degree five with bounded coefficients. The second read therefore has leading poles at \(1/2\) and \(1/3\) instead of the unmarked pole at 1.

Precisely, for any \(\epsilon>0\),
\[
 \#\{n\le X:\ \forall p,\ v_p(n)\in\mathcal P\}
 =\zeta(3/2)R(1/2)X^{1/2}
  +\zeta(2/3)R(1/3)X^{1/3}
  +O_\epsilon(X^{1/5+\epsilon}).
\]
The constants \(R(1/2),R(1/3)\) are positive by absolute convergence and positivity of each real local factor. To prove the error, first count \(a^2b^3\le X\) by a two-part hyperbola at \(K=\lfloor X^{1/5}\rfloor\): one of \(a,b\) is at most \(K\), and the square \(a,b\le K\) is counted twice. The two sums of floors give the indicated zeta constants using the elementary power-sum remainder. The correction \(-2X^{1/2}K^{-1/2}+3X^{1/3}K^{1/3}-K^2\) is \(O(X^{1/5})\), by comparison with \(K=X^{1/5}\), where it vanishes. Finally convolve with the coefficients of \(R\), using absolute convergence at \(1/5+\epsilon\) for the errors and tails (reduce \(\epsilon\) if needed so this is below both main exponents).

The finite rank laws behind the earlier Ferrers and tournament work do not produce this diagonal by mere counting. The rank \(e\) forgets the sign orientation of A-sites, the state \((e,\chi)\) transports it, and the chosen functional \(3e+\chi\) converts it into a language recognizable by an actual binary carry valuation. These are three successive readouts. In the tournament and marked square-sum problems a corresponding next-state rule still has to be realized by a physical construction. The additive decoder and analytic Euler product do not supply that missing seam.
