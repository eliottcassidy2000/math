# The discrete second-moment frontier for the microscopic one-hit tape

**Proved for the cyclic integer-tape model, not for actual primes.** Let (b=2/3), fix (b<\mu<1/\sqrt{2\log 3}), and set (\delta=\mu-b), (\nu=2\mu^2), (f_j=(j/\nu)e^{-j/\nu}), and (F=bf_1). The score averages (f_{M_i(M_{i+1}+M_{i+2})}). Let (S_K) be its limiting supremum with mean calibrated to (\mu) and second moment at most (K).

[The sharp leading law](https://github.com/eliottcassidy2000/math/blob/2425fca6e0e69f449afeedcb9520e958f2c5b51f/research/hardy-littlewood-microscopic-moment-gap-sharp-constant.md) is (K(F-S_K)\to F\delta^2). In fact the whole algebraic asymptotic, including a lattice ripple, comes from a two-height moment cover.

Let (L(h)) be the linear interpolation of (n^2) between integers. For large (K) define (h\ge2) by
$$
K=b+\delta\frac{L(h)-b}{h-b},\qquad P=\frac{\delta}{h-b}.
$$
There is a unique such (h) because the right side is continuous, unbounded, and strictly increasing on each integer interval. Then for some (\kappa_\mu>0)
$$
0\le FP-(F-S_K)\ll_\mu e^{-\kappa_\mu K}.
$$
In particular put (B=b+2b\delta), (t=K-B), and (\xi=\{h\}(1-\{h\})). Then
$$
F-S_K=F\left(\frac{\delta^2}{t}+\frac{(b^2-b+\xi)\delta^4}{t^3}\right)+O_\mu(t^{-5}).
$$
The correction from adjacent integer spike heights first enters at order (K^{-3}); the (K^{-2}) coefficient is (F\delta^2 B). No smooth relaxation retains the order-(K^{-3}) phase.

## Upper estimate for the deficit

Use three long constant-pattern regions in one cycle: (011), (a=\lfloor h\rfloor), and (a+1). Their proportions are (1-P,P(1-\{h\}),P\{h\}). The mean is (b+P(h-b)=\mu) and the second moment is (b+P(L(h)-b)=K). Approximate by rational proportions with moment slack (using (K'<K) then (K'\uparrow K) if necessary). Interfaces have vanishing proportion and all scores are nonnegative. Thus (S_K\ge (1-P)F).

## Lower estimate for the deficit

Delete sites with (M_i\ge A=\lfloor\varepsilon a\rfloor), for a fixed sufficiently small (\varepsilon>0). Write (p) for their fraction and (d) for the gap from (F) on the compressed low tape, **normalized by the original length**. The case with no lows is ruled out for calibrated mean when (A>\mu). A report avoiding highs retains its score after compression, all new scores are nonnegative, and each old report touching a high site is either zero or at most (f_A). Thus
$$
D=F-\text{score}\ge pF+d-3pf_A.
$$
This follows the peer deletion argument, but here the residual (d) pays for any change in the low moments.

Specifically, if (e_1,e_2) are the first and second low moments (normalized by original length), then (e_1\le b(1-p)+C_\mu A d), and (e_2\ge b(1-p)-C_\mu d). Indeed on any compressed integer tape the clipped occupied density differs from (b) by at most a fixed multiple of its own gap, by the two branches of [the exact envelope](https://github.com/eliottcassidy2000/math/blob/bd9c798c9ee4ce1e3c213cf826bcadd0b89c5f17/research/hardy-littlewood-one-hit-sharp-microscopic-scale-fence.md). The same holds for the density of counts at least two: a high count either starts a clipped size-one pool (where its clipping saves at least (f_1-f_2)) or starts an occupied clipped pool not of size one (bounded in density by the clipped occupancy estimate and the score). Multiplying by the low fraction gives the claimed normalization. The second inequality also uses (m^2\ge1) at occupied sites.

For every integer (m), (m^2\ge(2a+1)m-a(a+1)). Apply that chord only on the high set:
$$
K\ge e_2+(2a+1)(\mu-e_1)-a(a+1)p
\ge b+(2a+1)\delta-Qp-C_\mu[1+(2a+1)A]d,
\qquad Q=a(a+1)-2ab.
$$
For the three-region construction the first expression has equality. In particular (K=b+(2a+1)\delta-QP). Consequently (p\ge P-C_\mu[1+(2a+1)A]d/Q). Choose (\varepsilon$ so that (F C_\mu[1+(2a+1)A]/Q<1/2) for all sufficiently large (a). Substituting proves (D\ge FP+d/2-3f_A). All displayed estimates remain true in the limit of vanishing calibration error, since (K), hence (a), is fixed at that stage. As (a\asymp_\mu K), the remaining (f_A) is exponentially small.

Finally (L(h)=h^2+\xi) gives (t=\delta^2/P+(b^2-b+\xi)P). Expanding the small root proves the stated uniform expansion in the bounded phase $\xi$.

## Transfer and boundary

The useful combination is a nonnegative seam deletion *plus* a signed integer chord, with the deleted tape's residual deficit charging every attempted low-moment drift. A pure Cauchy or real-height relaxation loses the ripple. A bounded second moment for arithmetic tapes gives a comparison to this model maximum on this scale; it does not establish any asserted arithmetic pool asymptotic or the Hardy–Littlewood prime deficit bound.
