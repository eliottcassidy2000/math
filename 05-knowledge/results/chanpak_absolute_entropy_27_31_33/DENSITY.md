# Every fixed loss in the finite tail bank misses a positive density of odd heights

**PROVED with a finite-exact coefficient certificate.** Fix the 26 kernels through order seven and 52,570 right signatures through order eight used in the [tail census](tail_targets.py). For **every** fixed loss represented in this bank, the lower heights miss a positive lower density of odd integers. At loss two they miss more than **43.8%** of the odds asymptotically. The same conclusion at loss two holds on intervals $[X,X+L]$ with $L/\sqrt X\to\infty$ and $L\le X$.

This permits different losses to cover one another's gaps. For the full bank, even after the exact containment reduction below, the average number of retained labelled representations is approximately **38.61647 per odd integer**. At every fixed modulus, their multiplicity on each odd-compatible residue class is sufficient for coverage; its density as a set remains open.

## The number of representations on one tail

Write one transfer as $G(y)=B+\beta y+\alpha F(y)+\gamma(y\bmod2)$, with $\alpha,\beta>0$. The recurrence $F(0)=0$, $F(2t+1)=F(t)$, $F(2t)=F(t)+t+(t\bmod2)$ implies $0\le F(t)\le t$ and $F(t)$ even. For the even-argument induction with $t$ odd, use $F(t)\le t-1$.

**PROVED.** The number of nonnegative integer inputs with $G(y)\le X$ is
$$
    w(\beta,\alpha)X+O_{G}(\sqrt X),\qquad
    w(\beta,\alpha)=\frac{\log(1+\alpha/\beta)}{\alpha}.
$$
Different inputs yielding the same height contribute separately. Write $y=Dt+s$ with $D=2^k$, $0\le s<D$, and let $c_s=D-1-\operatorname{rev}_k(s)$, where the reversal uses exactly $k$ bits. Appending the suffix digit by digit gives
$$
 F(Dt+s)=F(t)+c_s t+F(s)+[s<D/2](t\bmod2),\qquad k\ge1.
$$
Each zero in the suffix adds the current prefix, whose coefficient of $t$ is its binary place in reversed order. Only the first appended zero can read the parity of $t$ itself, and it does so precisely when the first appended bit is zero. The terms independent of $t$ are obtained by setting $t=0$. [Earlier binary split used for target inversion](../chanpak_fixed_width_from_below_20261202/README.md)

On suffix $s$, the slope lies between $D\beta+\alpha c_s$ and $D\beta+\alpha(c_s+1)$ up to an additive $O_G(D)$. Counting $t$ in these two intervals incurs $O_G(1)$ endpoint error per suffix. The $c_s$ permute $0,\ldots,D-1$, so the upper and lower sums are endpoint Riemann sums for $\int_0^1(\beta+\alpha u)^{-1}\,du$, with discrepancy $O_G(1/D)$. Take $D$ within a factor two of $\sqrt X$. For a fixed suffix $s$ of width $k$, its separate limiting contribution is
$$
 w_s=\frac1\alpha\log\!\left(1+\frac{\alpha}{D\beta+\alpha c_s}\right).
$$
Indeed the suffix induces the same transfer on $t$ with linear coefficient $D\beta+\alpha c_s$ and the same $\alpha$.

## Conditioning on an arithmetic progression

**PROVED.** Let $m\ge1$, $k=\max(1,v_2(m))$, $D=2^k$, and $g=\gcd(m,D\beta,2\alpha)$. Among inputs whose height is at most $X$, the number producing residue $r\pmod m$, divided by $X$, tends to
$$
  \frac{g}{m}
  \sum_{\substack{0\le s<D\\
     B+\beta s+\gamma(s\bmod2)\equiv r\pmod g}} w_s .
$$

To prove uniformity before the final digits, record $(y,F(y))$ modulo $2m$. Appending a random fair bit defines a finite chain on all pairs with even second coordinate. For each destination the last bit is forced, the first coordinate has exactly two predecessors, and for each predecessor the second coordinate is uniquely recovered by subtracting the recurrence increment. Hence the uniform distribution is stationary. At first coordinate zero, append $j$ ones and then $\ell$ zeros, where $j\ge2$, $2^j\equiv1$ modulo the odd part of $m$, and $\ell\ge v_2(2m)$. This returns the first coordinate to zero and adds
$$
             (2^\ell-1)(2^j-1)+1
$$
to the second. This increment is 1 modulo the odd part of $m$. If $m$ is even it is 2 modulo 4, so it generates all even second coordinates modulo $2m$. From the resulting states at zero, appending a chosen integer reaches any first coordinate with any prescribed even second coordinate. Conversely one can return the first coordinate to zero by appending a sufficiently long suffix in the required residue modulo $2m$. This proves irreducibility. The zero loop gives aperiodicity. Thus long fair suffixes mix uniformly from every starting state. Partitioning any initial interval of integers into aligned complete blocks of $2^j$ consecutive inputs and a remainder shows the same equidistribution on ordinary prefixes, by taking the interval length to infinity and then $j$ to infinity.

Now momentarily fix a longer final suffix of length $K\ge k$. Before this suffix the state is uniform. After appending it, $y\bmod m$ is uniform within the coset of $D\mathbb Z/m$ specified by its last $k$ bits $s$. The even $F$-coordinate remains uniform independently because it undergoes a translation depending solely on the initial first coordinate. Thus $G\bmod m$ is uniform on the coset of $g\mathbb Z/m$ in the formula. Apply this proportion to the two slope bounds for each long suffix, take $X\to\infty$, and then take $K\to\infty$. Their discrepancy vanishes; the contributions belonging to suffix $s$ sum to $w_s$.

## Remove exact copies before taking density bounds

Splitting any transfer by its last input bit gives two whole transfers on $t$, with coefficients listed in the order $(B,\beta,\alpha,\gamma)$:
$$
 (B,2\beta+\alpha,\alpha,\alpha),\qquad
 (B+\beta+\gamma,2\beta,\alpha,0).
$$
If a transfer in the bank is obtained by following these branches from another one, its image is already included in the ancestor's image. Process each $\alpha$ in increasing $\beta$, discarding exact duplicates and marking all descendants of each retained root up through the largest input $\beta$ at that $\alpha$. Both child slopes increase strictly. This finite procedure preserves the union for nonnegative inputs. Restricting the zero tail to strong seeds changes at most finitely many output values. Other coincidences may remain.

For the numerical certificate let $S=10^9$ and round every individual rational upper bound upward to a multiple of $1/S$. All bank heights are odd. On all odds the representation ratio of one retained transfer is $2w\le2/\beta$. For the class $5\bmod6$ put $e=\gcd(3,\alpha,\beta)$; the progression formula bounds the representation ratio per member of that class by
$$
 \frac{2e\,[B\equiv5\pmod e]}{2\beta+\alpha}
 +\frac{2e\,[B+\gamma\equiv5\pmod e]}{2\beta}.
$$
Here the even and odd input suffixes have $c_s=1$ and $0$, respectively; $B$ is odd and $\beta+\gamma$ is even. Representation ratios bound the upper density of distinct represented heights.

* At **loss two**, 6,409 distinct transfers reduce to 1,513 roots. Their representation ratio is approximately 0.561414. The replay certifies a strict upper bound of 0.562 by a 256-piece left Riemann sum of $2/(\beta+\alpha u)$ for each root, rounded upward throughout.
* At **loss eighteen**, 21,072 transfers reduce to 12,688 roots. Their unconditional ratio is approximately 1.04829; the rational upper bound on $5\bmod6$ is below 0.509. This exhibits a positive-density omission even where the unconditional first moment exceeds one.
* For **every other fixed loss**, the rounded sum of $2/\beta$ alone is below one.
* With **all losses combined**, 1,366,600 distinct transfers reduce to 1,218,488 roots. Those with $\gcd(\alpha,\beta)=1$ alone contribute more than **13.64 labelled representations per odd** in each fixed odd residue class, by summing $2/(\beta+\alpha)$ rounded downward. In fact $\alpha$ is odd in this bank, so such a transfer is uniform within the odds at every even modulus by the progression formula. This explains precisely why the first-moment obstruction does not settle the union.

Run from this directory, with the same `gentourng` used by the [bank builder](tail_targets.py). The [budget replay](density_budget.py) uses the emitted coefficients only and never scans a target-height interval.

~~~sh
python3 -B tail_targets.py --kernels-through 7 --order 8 --emit > /tmp/tournament-tail-bank.dat
python3 -B density_budget.py < /tmp/tournament-tail-bank.dat
~~~
