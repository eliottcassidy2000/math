# What factors, what swaps, what really hits

Extends [doubling and Cullen–Woodall](../lemoine_cullen_woodall_dyadic_anchors_20261204/README.md), [Fibonacci phase rigidity](../doubling_unimodular_fibonacci_phase_20261204/README.md), [the earlier hypotenuse Euler product and positivity selector](../ap_square_odd_zeta_20261019.md) and [the order-six rational-cycle lift](../moore57_quadratic_tensors_20261125/INTEGER-ORBITS.md). Below A,B,C count primitive positive triples by odd leg, even leg and hypotenuse respectively. The two legs are distinguished by parity.

## 1. Three coordinate projections of one triangle

Write \(L(x)=(1+x)/(1-x)=1+2x+2x^2+\cdots\). For \(\Re s>1\), set
\[
F(s)=\prod_{p>2}L(p^{-s})=\frac{\zeta_{\rm odd}(s)^2}{\zeta_{\rm odd}(2s)},\quad
G(s)=\prod_{p\equiv1\bmod4}L(p^{-s})
=\frac{\zeta(s)L(s,\chi_4)}{(1+2^{-s})\zeta(2s)}.
\]
Then, with D denoting each counting function's Dirichlet series,
\[
1+2D_A=F,\qquad D_B=\frac{2^{-2s}}{1-2^{-s}}F,\qquad 1+2D_C=G.
\]

* Odd leg \(a=uv\), odd \(\gcd(u,v)=1\), taking \(u<v\). The other sides are \(b=(v^2-u^2)/2,\ c=(v^2+u^2)/2\). A prime power must go entirely to one slot. Swapping the slots fixes only \((1,1)\), the omitted degenerate triangle. Thus \(A(a)=2^{\omega(a)-1}\) for odd \(a>1\), zero otherwise.
* Even leg \(b=2^e m\), \(m\) odd. Euclid's parameters are coprime, of opposite parity, and multiply to \(2^{e-1}m\). Thus \(e\ge2\) and the even slot is already marked. No division by two: \(B(b)=2^{\omega(m)}\). Each odd-leg triangle at \(m>1\) produces two even-leg triangles at \(2^e m\), via Euclid pairs obtained by multiplying either factor by \(2^{e-1}\). This is a two-to-one correspondence in the reverse direction, not an identity between side lengths of one triangle. Example at \(m=21,e=2\): the odd-leg fibers at 21 give factor pairs (1,21),(3,7); even leg 84 gives Euclid pairs (21,2),(42,1),(7,6),(14,3).
* Hypotenuse \(c=r^2+s^2\) with coprime opposite-parity parameters. A rational odd prime dividing \(c\) must split in Z[i], and the full prime-power packet goes to one of the two conjugate Gaussian primes, else a common divisor enters both coordinates. Conjugation interchanges all choices; its only fixed allocation is the empty one. Thus \(C(c)=2^{\omega(c)-1}\) if all its prime factors are \(1\bmod4\), for \(c>1\), and zero otherwise. The equality \(A(c)=C(c)\) on this support comes from the same binary-choice product, not from the same triangles.

Example: 21 is an odd leg of (21,20,29) and (21,220,221), but never a primitive hypotenuse. At 65 both fibers have size two: as an odd leg, the two other side pairs are (2112,2113),(72,97); as a hypotenuse, the leg pairs are (16,63),(33,56). Even leg 84 has four, despite 84 being impossible on both odd channels. The ratio \(F/G\) is exactly the product over \(p\equiv3\bmod4\) with the same local rule. This isolates what inert primes contribute to a leg but are barred from contributing to a primitive hypotenuse.

### Growth checks

As \(X\to\infty\), the odd-leg and even-leg totals up to \(X\) are each \(X\log X/\pi^2+O(X)\). For the odd leg, count ordered odd u,v with uv≤X and gcd1 by odd Möbius inversion; the unrestricted odd-pair count is \((Y/4)\log Y+O(Y)\), and \(\sum_{d\ {\rm odd}}\mu(d)d^{-2}=8/\pi^2\). Remove the degenerate and divide by two. For the even leg, sum the doubled odd-leg totals at \(X/2^e,\ e\ge2\) and include the pure powers of two; the geometric weights sum to 1/2. For the hypotenuse, count lattice points in the sector \(0<s<r,\ r^2+s^2\le X\), area \(\pi X/8\); count opposite-parity points at density \(1/2\) then apply odd Möbius inversion. The total is \(X/(2\pi)+O(\sqrt X\log X)\). Thus the inert-prime filter changes order of growth, not just a finite fraction of the coefficient list.

## 2. What the reciprocal factor does, and the shape lost by projection

In Euler's product the transfer is \(p^s\mapsto 1-p^{-s}\), with inverse local factor collecting every allowed exponent. The exact log series in the primitive two-choice case is
\[
\log L(x)=2\sum_{j\ge1,\ j\ {\rm odd}}\frac{x^j}{j}.
\]
The even powers cancel in the log, not in the set of allowed prime powers. Unique factorization changes a product of multiplicative packets to a sum of their logarithms. It does not turn an additive prime condition into independent packets.

For the odd leg, retain the lost signed log-ratio \(h=\log(v/u)\). Then
\[
c/a=\cosh h,\qquad b/a=|\sinh h|,\qquad
\sum_{u,v\ {\rm odd},\ (u,v)=1}(uv)^{-s}(v/u)^t
=\frac{\zeta_{\rm odd}(s+t)\zeta_{\rm odd}(s-t)}{\zeta_{\rm odd}(2s)}
\]
for \(\Re s>1+|\Re t|\). The local factor is \((1-p^{-2s})/[(1-p^{-s+t})(1-p^{-s-t})]\); swap sends \(h\) to \(-h\). In particular the hypotenuse at fixed odd leg is literally the AM/GM ratio of \(u^2,v^2\) times \(a\). A cutoff \(c\le C_0\) at fixed \(a\) becomes a short signed-subset-sum window \(|h|\le\operatorname{arcosh}(C_0/a)\) on the log prime-power packets. The product at \(t=0\) cannot see that window.

For the hypotenuse the replacement is circular phase. For Gaussian ideals put \(\psi_j((z))=(z/\bar z)^{2j}\). The Fourier-weighted sum over primitive odd Gaussian ideals is exactly
\[
G_j(s)=\frac{L_{\mathbb Q(i)}(s,\psi_j)}
{\zeta(2s)(1+(-1)^j2^{-s})}.
\]
At a split prime, the numerator local denominators use phases \(\xi,\xi^{-1}\), so multiplying by \(1-p^{-2s}\) removes the terms using both conjugates; inert primes cancel, and the 2 factor is \(1+(-1)^j2^{-s}\). For each primitive triangle with Euclid angle \(\theta=\arg(r+is)\), both conjugate ideals occur and total \(2\cos(4j\theta)\). Thus \(G_j=1+2\sum c^{-s}\cos(4j\theta)\). The phase is the missing datum in the [earlier positive-label AP square-sum selector](../ap_square_odd_zeta_20261019.md). This is an exact Hecke interface, not a statement about locations of zeros.

## 3. The reciprocal-complement operation has three charts

The map \(R(x)=1-x^{-1}\) on the projective line cycles \(x,(x-1)/x,1/(1-x)\); their product is −1. Its integral representative \((v,u)\mapsto(v-u,v)\) has third power −I. This is the same difference/rotation mechanism as the prior projective order-six lift, without claiming that the rational quadratic dynamical map equals R.

For coprime odd \(0<u<v\), the primitive signed coordinate pairs are \((v,u),(v-u,v),(-u,v-u)\), with parity types odd/odd, even/odd, odd/even. For the two noninitial states take absolute values and put the larger Euclid parameter first. Use the odd-factor chart for the first and the usual Euclid chart for the other two. The resulting hypotenuses are
\[
C_0=(v^2+u^2)/2,\quad C_1=v^2+(v-u)^2,\quad C_2=u^2+(v-u)^2.
\]
Here \(C_1-C_2=2b\) and \(C_2-C_0=(v-u)(v-3u)/2\). The only within-orbit equality is \(C_2=C_0\) at \((u,v)=(1,3)\), giving the (3,4,5) triangle twice plus (5,12,13). At (3,7) the orbit gives (21,20,29), (33,56,65), (7,24,25). Thus 7 and 21 enter the same three-chart construction *without* implying that they are excluded Hamiltonian-path counts. For \(p^s\) the very same Möbius map appears in the local factor, but Euler's product only uses the reciprocal of one chart. In particular the three moves do not preserve the positive real range \(x>1\).

## 4. Exact target: preserve a prime packet but add a square-sum edge

Let \(m=pq\) be a product of distinct odd primes. The nontrivial odd-factor triangle for m uses \(u=\min(p,q),v=\max(p,q)\), not (1,m). Its two Lemoine readings are \(p+2q,q+2p\). Swapping leaves the product and the unmarked triangle invariant, while the sum changes by \(q-p\). The two readings can be adjacent exactly for twins. A single target \(N\) is one of these readings iff
\[
N^2=8m+d^2,\qquad
d\equiv N\bmod 4,\quad
p=(N+d)/2>1,\quad q=(N-d)/4>1 .
\]
Here N is positive odd and d is signed, and if an odd square is found there is a unique choice of its sign satisfying the congruence. The reconstructed positive integers have product m, so the >1 requirements make them the two primes. These conditions are equivalent to finding a specific square-sum edge from label \(8m\) to label \(d^2\), not just a factorization. The excluded degenerate outputs would be \(m+2,2m+1\). If the doubled prime were 2, keep that one case separately by testing \(N-4\) for primality. Example: \(m=35\) has readings 19 and 17, with signed residuals −9 and −3, and both target squares share the label 280. Swapping or forgetting the factor marking is an exact, controlled loss of information; no independent Euler factors count the condition of a prescribed N.

For all odd N, the exact unrestricted order-sensitive count with distinct primes is the coefficient of \(z^N\) in
\[
P(z)P(z^2)-P(z^3),\qquad P(z)=\sum_{p\ {\rm prime}}z^p.
\]
The corresponding marked multiplicative packet series is \(\sum_{p\ne q}(pq)^{-s}=P_{\rm prime}(s)^2-P_{\rm prime}(2s)\) when \(P_{\rm prime}(s)=\sum_p p^{-s}\). The diagonal subtraction is directly parallel; the two convolution laws are different. One Euler product on integers cannot by itself guarantee the individual coefficients of this additive series are positive.

Exact finite cross-checks: independent Euclid enumeration recovered all three coordinate multiplicities through 1200; the signed reconstruction recovered the orientation of 9119 distinct odd-prime representations at \(7\le N\le1001\).

References: [primitive solutions with fixed hypotenuse](https://www.degruyterbrill.com/document/doi/10.1515/math-2021-0087/html); [Rudnick–Waxman angular characters](https://arxiv.org/abs/1705.07498); [prime hypotenuse as a separate target problem](https://ora.ox.ac.uk/objects/uuid%3A24e35e17-405e-40cd-bfec-85052f1b1c88/files/mf1b91ce88a964a82c2d9e350e0e65b77).
