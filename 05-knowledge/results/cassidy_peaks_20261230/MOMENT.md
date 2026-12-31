# How many exceptional rows survive?

**PROVED.** Keep all [integer rows](INTEGER.md), including every $j$ whether or not the return condition holds. Let $p=63/10$, and on $H\le h<2H$ put
$$
             X_0=j^{11}/H,\qquad T=\sqrt{jH}.
$$
Take $j^7/16\le H\le2j^{11}$ and sum over admissible rows in this interval. There is an absolute $C_0$ (for the fixed smooth cutoff) with
$$
 \begin{aligned}
 \frac1H\sum_h(\sqrt{|Q(j,h)|}-C_0)_+^p
       &\ll_\epsilon j^\epsilon X_0^{-1/2},\\
 \frac1H\sum_h |Q(j,h)|^{p/2}
       &\ll_\epsilon j^\epsilon X_0^{-63/146}.
 \end{aligned}                                                     \tag{1}
$$
Here $x_+=\max(x,0)$. In particular at height $V\ge2C_0$ there are at most
$O_\epsilon(j^\epsilon H/(\sqrt{X_0} V^{6.3}))$ rows with $|Q|\ge V^2$. The estimate includes the absolute value after imposing the common squarefree-product restriction. A single row exceeding every subpower along a sequence is still possible under (1).

## A variable sharp cutoff

For $B$ dyadic, $1\le B\ll R$, the [full-turn moment bound](../cassidy_six_20261229/FULLTURN.md#integration) gives
$$
    \frac1R\int_{R/2}^{3R}|S_B(s)|^p\,ds\ll_\epsilon R^\epsilon B^{-1/2}.
                                                                    \tag{2}
$$
Indeed for heights above 1 the two terms in the separated count cost at most
$O_\epsilon(R^\epsilon(1+\sqrt B V^{p-2}/R))$ per dyadic height after multiplying by $\sqrt B$. The latter ratio is subpower since $V\ll_\epsilon R^{27/208+\epsilon}$ by the bound used there and $V\ll B^{1/4}$. More explicitly $\sqrt B\le\sqrt R$ alone need not suffice here. Use also $B\ll_\epsilon R^{1+\epsilon}/V^2$ from the [physical estimate](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs), giving $R^{-1/2+\epsilon}V^{p-3}$ with $(p-3)27/208<1/2$. Below height 1 use the second moment in that same estimate. Fixed changes of radius range follow by a finite covering and, for $B$ comparable to or larger than the local radius by a bounded factor, the [short-radius bound](../cassidy_near_zero_20261229/TENT.md#physical-normalization) and second moment. Under Hardy the supremum itself is $\ll_\epsilon R^\epsilon$ by disk convolution.

Write
$$
 P_{Y'}(s)=(Y')^{-3/4}\sum_{Y'<m\le2Y'}g(m)e(s\sqrt m).
$$
For $1\le Y\ll R$, (2) continues to hold with $B^{-1/2}$ replaced by $Y^{-1/2}$ and the integrand replaced by
$$
        \sup_{Y/2\le Y'\le2Y,\ |w|\le 2/\sqrt Y}
                       |P_{Y'}(s+w)|^p.                              \tag{3}
$$
The pointwise bound under Hardy continues to hold too. To see both, sum the boundedly many smooth dyadic bands $B\asymp Y$ forming a partition of unity on the desired integers. Apply the multiplier
$$
      \tfrac14(Y/Y')^{3/4}u^{3/2}
                    [\sqrt{Y'/Y}<u\le\sqrt{2Y'/Y}],\qquad
                            u=\xi/\sqrt Y.
$$
Move the two endpoints into gaps between consecutive frequencies $\sqrt{m/Y}$ and smooth the jumps there at scale $c/Y$. This preserves all sampled values including the endpoint convention, since the gaps are $\gg 1/Y$. Bounded $Y$ is trivial. The inverse kernel in $v$ is bounded uniformly by
$$
                 C_A(1+|v|)^{-1}(1+|v|/Y)^{-A}.
$$
Use the bounded total variation and the $O_A(Y^A)$ integral of the absolute derivative of order $A+1$. The same envelope up to a constant works for translations by at most two in $v$. Convolution shifts $s$ by $v/\sqrt Y$ and has norm $O(\log(2Y))$ even with the supremum inside the integral. The tail $|v|>c'R\sqrt Y$ is negligible to any power by choosing $A$ large, since $R/\sqrt Y\gg\sqrt R$. Apply Minkowski with slightly enlarged intervals in (2). This proves (3) and also [the sharp bound (8)](INTEGER.md#necessity-of-the-integer-test).

## Sampling and the sign discontinuities

Use any integer dilation $1\le d\le2X_0$ and harmonic $1\le k\le j^4$. Set $Y=X_0/d$, $Y'=X/d$ at row $h$, and $R=k\sqrt d\,T$. Then $Y\ll R$ and the sites $s_h=k\sqrt{djh}$ are spaced by $\gg R/H$. Integrate (3) on intervals of radius $1/\sqrt Y$ around the sites. The multiplicity is $O(1+H/(R\sqrt Y))$. Hence
$$
 \left(\frac1H\sum_h|P_{X/d}(s_h)|^p\right)^{1/p}
 \ll_\epsilon j^\epsilon (X_0/d)^{-1/(2p)}
                  (1+k j\sqrt{X_0}/T)^{1/p}.                        \tag{4}
$$
Bounded $Y$ follows directly. All radii are polynomial in $j$, so losses can be absorbed by reducing epsilon.

For $0\le a\le 1/(2(p+1))$ use the smooth majorant and minorant in [the sign test](INTEGER.md#necessity-of-the-integer-test) with $K_0=8+\lceil X_0^{1/4+a}\rceil$. The mean coefficient contributes at most $C X_0^{-a}$ to $|T_g(dh)|$, uniformly in $d$. The rest is bounded by a nonnegative function $R_d(h)$ with
$$
 \|R_d\|_{p,H}\ll_\epsilon j^\epsilon (X_0/d)^{-1/(2p)}X_0^{a/p},
 \qquad \|u\|_{p,H}^p=H^{-1}\sum_h|u(h)|^p .                      \tag{5}
$$
Indeed $jX_0^{3/4}/T\ll1$ on the chosen range. Sum (4) with coefficients $O_A(k^{-1}(1+k/K_0)^{-A})$ and use the trivial estimate above $j^4$ with large $A$. This controls both signs, since the weights $g$ are nonnegative. The mean term is kept separate from the moment.

## Passing to the pair score

Put $\nu=3/4-1/(2p)>1/2$. The Euler multiplier from $g$ to $f[D]$ in [the prime calculation](INTEGER.md#the-prime-calculation-at-fixed-j) has absolute Dirichlet sum at $\nu$ bounded by
$$
 C_\nu L_D,\qquad L_D=\prod_{\ell\mid D}\frac2{\ell^\nu-2}
$$
for squarefree $D$ supported on retained primes. All other nonzero terms of the Möbius sum are absent. The constant is finite since the unmasked factors differ from 1 only in degree two or higher outside finitely many primes. Also $\sum_D L_D^2<\infty$ since $2\nu>1$. By (4) of the sign test and (5) above, for each such $D$
$$
 |T_{f[D]}(h)|\le C' L_D X_0^{-a}+R'_D(h),\qquad
 \|R'_D\|_{p,H}\ll_\epsilon L_D j^\epsilon X_0^{-1/(2p)+a/p}.
$$
This uses the factor $d^{1/(2p)}$ in (5) exactly once. Terms with $dh>2j^{11}$ vanish. Now $\sqrt{|Q|}\le(\sum_D |T_{f[D]}|^2)^{1/2}$. Use the triangle inequality in the label norm and Minkowski in $L^{p/2}$ for the squares of the remainders. Taking $a=0$ proves the first line of (1). Taking $a=1/(2(p+1))$ equalizes the exponents and proves the second.

**Limit of counting.** For example on the original scale $t=M^{41/40}$, $Y\asymp M$, $j\asymp M^{61/240}$, the row near $t^2/j$ lies at $H\asymp M^{431/240}$. Even before allowing dilation, the first upper bound at $V=M^{1/80}$ allows a positive power of $M$ rows. The [single-peak implication](INTEGER.md#what-a-peak-forces) requires a witness in each of many nearby tables, potentially at a multiple of the original row. Equation (1) supplies no exclusion of one witness per table.
