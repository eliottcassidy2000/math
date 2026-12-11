# The complete wait of a due lot and its unpaid mass have the same leading profile

Fix an admissible prime clock and write $c=\varphi(q)$, $F(t)=t/c-\mu(t)$. A lot of infinitesimal weight $da/c$ has deadline $a$. In the earliest-to-earliest matching its full receipt time is $R(a)=\inf\{t:c\mu(t)\ge a\}$. Two different measurements on a band are the unpaid mass $F(a)_+da$ accruing there, and the **entire late weight times time overdue** of all lots due there, $(R(a)-a)_+da/c$. A lot of the latter kind may be paid outside the band.

**PROVED using the cited fixed-clock explicit formula.** For $Z\ge2$ the signed density difference satisfies
$$
 \int_Z^{2Z}\left|\frac{R(a)-a}{c}-F(a)\right|da
      \ll_{q,d} Z^{5/4}(1+\log Z)^2 .
$$
Consequently the entire wait, booked at each deadline, costs $O_{q,d}(Z^{3/2})$ on the band. The full cost of all deadlines through $X$ is $O_{q,d}(X^{3/2})$ by a geometric sum. Both follow without an epsilon in the exponent. The estimate for densities transfers every measurable deadline-time selector, even one chosen from the actual path, to the accrual-time cost with the same absolute error. It also transfers all age thresholds simultaneously by the contraction $x\mapsto(x-A)_+$. Thus the clock and parity theorem applies when sampling a deadline in proportion to the full eventual waiting bill. [Fixed-clock spectral bounds and arithmetic input](SPECTRAL-AREA.md) · [Physical time and the one common bit](PHASE-DEBT.md)

**Proof by smoothing before inversion.** Put $U(t)=c\mu(t)=t-cF(t)$. On $J=[Z/2,3Z]$ use the height-$T$ truncation $F_T(t)=\sqrt t G_T(\log t)$ of the zero sum. The local Gram bounds of the fixed-clock theorem, applied on finitely many log bands, give
$$
 \int_J |F-F_T|\ll Z^{3/2}\frac{\log(2T)}{\sqrt T}+Z(1+\log Z),
 \qquad
 \int_J |F_T'|\ll \sqrt{ZT}\log(2T).
$$
The second inequality follows by applying the Gram estimate to $i\gamma c_\gamma$: their absolute sums over unit frequency blocks are $O(\log(2+|j|))$. Direct summation also gives $\sup_J|F_T|\ll\sqrt Z(1+\log T)^2$ and $\sup_J|F_T'|\ll Z^{-1/2}T\log(2T)$. All constants here and below can depend on the fixed arithmetic clock.

Take $T=\sqrt Z/(1+\log Z)^2$ for sufficiently large $Z$. The smoothed receipt map $V(t)=t-cF_T(t)$ now has derivative at least $1/2$. Both $U$ and $V$ cover the deadline range $[Z,2Z]$ between the endpoints of $J$, by the fixed-modulus prime number theorem for $U$ and the supremum bound for $V$. For any two increasing receipt functions with this endpoint property, the areas between their graphs and inverses satisfy
$$
 \int_Z^{2Z}|U^{\leftarrow}(a)-V^{\leftarrow}(a)|\,da
 \le\int_J |U(t)-V(t)|\,dt .
$$
Indeed slice the set between the two graphs horizontally and vertically; discarding slices at levels outside $[Z,2Z]$ can only reduce its area. The same argument handles jumps and flat intervals with generalized inverses. Here $U^{\leftarrow}=R$, whereas $V^{\leftarrow}(a)-a=c F_T(V^{\leftarrow}(a))$.

Write $M=c\sup_J|F_T|$. The displacement of the latter inverse is at most $M$. By the fundamental theorem of calculus and Fubini,
$$
 \int_Z^{2Z}|F_T(V^{\leftarrow}(a))-F_T(a)|da
 \le 2M\int_J|F_T'(t)|dt\ll Z\sqrt T\,(1+\log T)^3 .
$$
Combine the three comparisons, first of inverses, then of arguments in $F_T$, then of $F_T$ and $F$. The selected $T$ balances the two leading estimates at $Z^{5/4}(1+\log Z)^2$. Finite initial $Z$ are absorbed in the fixed-clock constant. No independence of zero ordinates or prime dates is used. [Gram estimate for the frequency derivative](PHASE-DEBT.md)

**Booking the bill on receipt instead.** Let $G(X)$ be the total eventual late weight times delay of lots *already paid* by $X$, and $A(X)=\int_0^X F(t)_+dt$ the accrued bill. There is an exact boundary formula
$$
                         A(X)-G(X)=\frac{c}{2}F(X)_+^2 .
$$
An unfinished rank $u$ contributes elapsed age $X-cu$ exactly for $\mu(X)<u<X/c$. Integration gives the displayed triangle. In particular the complete late bills booked on receipts through $X$ are also $O_{q,d}(X^{3/2})$. The finer total-variation estimate for due-time densities cannot hold for the receipt-time measure itself: that measure is atomic at eligible prime powers, while the other two have time densities.
