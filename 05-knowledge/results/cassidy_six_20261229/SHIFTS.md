# Removing pairs through the nine-sixteenths power

**PROVED reduction at order 160.** Use the [squarefree-product theorem](../../../research/torus-hardy-coprime.md#the-statistic), which arrived during this session. The following three changes can be made together.

1. Keep its lower cutoff $a=2\beta/67+2\cdot10^{-12}$, and take
   $b=1-0.999\beta/(769/10)$ for the upper cutoff. This narrows the unresolved interval by [the new high-band estimate](BUDGET.md).
2. Average the common tent scale $c_0$ against any fixed smooth probability density compactly supported in $(1/8,\lambda/8)$, with $\lambda$ Cassidy's constant. Keep $\Lambda=\lambda^2$ for the dilations.
3. For the bands $M\le R\le M^{1.03}$, including $R=M^{41/40}$, increase the distance required in **every** ratio test to
   $$
          \boxed{|vm_i-um_j|>M^{9/16}}.                            \tag{1}
   $$
   Keep the previous $M^{81/160}$ threshold on other bands.

More explicitly, let $R=\lambda^k$, use the parity-selected block from that theorem, $R^a<M<R^b$, and retain its squarefree products of 160 labels, supported on split primes above a sufficiently large fixed cutoff. The ratios are reduced with $1\le u,v\le4M$ supported on 2,5, including $u=v=1$. Use its signs, weights and 14 dilates in $Z(R)$. Then $Z(\lambda^k)\ll\lambda^{k\beta}$ as a **one-sided upper bound** for all $k\ge0$ is equivalent to the full order-160 band budget. The remaining statistic uses only $1/8<R|\Delta|<\lambda^{31}/8$. The estimate on it is **OPEN**. There is no claim that deletion of close pairs has a small absolute effect on each individual unsigned count.

The earlier cutoff came from interpolation with a trivial supremum for a pair. Here the extra cancellation comes from differencing **one factor of a representation number** and summing over all the starting positions. The phase of this difference is much smaller than the phase before differencing. We keep the hard inequality in (1).

## 1. A Fourier estimate for one slot

Write $H=M^{9/16}$, and let $f[D]$ denote the squarefree disk band of the [prime-removal argument](../../../research/torus-hardy-coprime.md#removing-powers-and-shared-primes), restricted to multiples of a squarefree $D$. Let $a_D(m)$ include its cutoff $\phi(m/M)$ and the factor $m^{-3/4}$. Set
$$
   F_D(t,\theta)=\sum_m a_D(m)e(t\sqrt m+\theta m),\qquad
   \mathcal D_H(\theta)=\sum_{|h|\le H}e(h\theta).
$$
For either sign of $t$ with $M^{5/8}\le |t|\le M^{1.04}$ and any nonzero integer $v$,
$$
 \boxed{\displaystyle
     \int_0^1|\mathcal D_H(\theta)|\,|F_D(t,v\theta)|^2\,d\theta
                    \ll_\epsilon M^\epsilon/D .}                    \tag{2}
$$
The fixed prime cutoff can enter the constant.

First remove the squarefree restriction by Dirichlet convolution. For $g(m)=r_2(m)/4$ the restricted coefficient before the factor 4 is $g*c_D$. At split primes above the cutoff not dividing $D$, the local multiplier of $c_D$ is $(1+2z)(1-z)^2=1-3z^2+2z^3$. On primes dividing $D$ it is $2z(1-z)^2$, since the slot must use that split prime exactly once. At small split primes use $(1-z)^2$, at inert primes $1-z^2$ and at 2 use $1-z$. An inadmissible divisor gives the zero sequence. Consequently
$$
          \sum_d |c_D(d)|d^{-3/4}\ll_\epsilon D^{-3/4+\epsilon}.     \tag{3}
$$
The ordinary factors differ from 1 by $O(\ell^{-3/2})$ in the absolute series outside the fixed cutoff and $D$. The forced factors cost at most $8^{\omega(D)}D^{-3/4}$. Apply the triangle inequality in weighted $L^2$ after inserting the convolution. It suffices to bound each term with $m=dn$, coefficient $4g(n)m^{-3/4}\phi(m/M)$, by $M^\epsilon d^{-3/4}$ in norm.

The absolute Dirichlet kernel is bounded by a constant times the sum of Fejér kernels
$$
                  \mathcal F_J(\theta)=
            J^{-1}\left|\sum_{j=0}^{J-1}e(j\theta)\right|^2
$$
over dyadic $1\le J\le 4H$. Indeed choose $J$ of order $\min(H,1/\|\theta\|)$ with $J\|\theta\|\le1/2$. Its kernel is $\gg J$, and the geometric series bounds $|\mathcal D_H|$ by a multiple of $J$. It suffices to treat each such $J$.

## 2. The short shift

Expand $g(n)=\sum_{ab=n}\chi_{-4}(a)$ and split at the smaller factor, breaking equality once. Call the smaller factor $a$ in either half, the larger one $b$, and $N=M/(da)$. We have $a\ll\sqrt{M/d}$, $b\asymp N$ and $N\gg\sqrt{M/d}$. For fixed $d,a$ the weight after removing $M^{-3/4}$ is smooth of bounded variation with one interval restriction and a character on one factor. In the square of the norm for $\mathcal F_J$, the two longer variables are $b,b+h$. The Fourier coefficient
$(1-|vdah|/J)_+$ is independent of $b$. Thus $|h|\le4H/(da)$, and the diagonal costs $O(N)$ before the factor $M^{-3/2}$.

For $d\le M^{1/8}$ and $h\ne0$ the phase in $b$ is
$$
      t\sqrt{da}\,(\sqrt{b+h}-\sqrt b),\qquad
      F=|t|\sqrt M\, |h|/N .
$$
Each derivative of orders 1 through 4 has constant sign and magnitude comparable to $F/N^j$ at order $j$, by the mean value theorem and $|h|/N\ll H/M$. Split into the four residue classes of $b$ when necessary and apply partial summation. These operations change the comparison constants only. Put $\xi=\log_M d$. Then
$$
 N\gg M^{(1-\xi)/2},\qquad M^{1/8}\ll F\ll M^{1.1025},\qquad
 0\le\xi\le1/8.
$$
The normalized sum over $b$ is
$$
                      \ll M^{-1/16+\xi/2}.                          \tag{4}
$$
Indeed use the second, third and fourth derivative estimates with transitions at $N^{3/2},N^{9/4}$ as in [the reciprocal proof](SITES.md#2-a-short-reciprocal-estimate). In the low range $F^{-1/2}\ll M^{-1/16}$. The other intermediate bounds cost at most $O(N^{-1/8})$. In the high range the first fourth-derivative term gives a saving on $M$ of
$(2-2\xi-1.1025)/14\ge1/16-\xi/2$. Throughout, $F\ll N^4$ with a power to spare. The differenced third-derivative parameters in the fourth derivative proof are admissible since $F^{6/7}N^{-3/7}\ll N^3$. For $d>M^{1/8}$ the trivial bound already gives the right side in (4).

Consequently the norm for each $d,a$ is at most a constant times
$$
    M^{-3/4}\sqrt{N}\left(1+
               \sqrt{\frac{H}{da}\,M^{-1/16} d^{1/2}}\right).
$$
Sum over $a\ll\sqrt{M/d}$. The first term contributes $O(d^{-3/4})$. In the second, $H M^{-1/16}=M^{1/2}$, leaving $O(d^{-3/4}/a)$ before summation. The triangle inequality, the logarithmic number of kernels and (3) prove (2), in fact with $D^{-3/2+o(1)}$ in place of $1/D$.

## 3. Removing the contacts

Use the [component expansion](../../../research/torus-hardy-coprime.md#excluding-nearby-ratios-at-the-same-time) with the new forbidden width on the indicated bands. Write $D,E$ for the prescribed slot divisors on a component of size two and $G(t)$ for its signed sum over forbidden pairs. For one ratio the integral against $\mathcal D_H(\theta)$ of the two slots with arguments $v\theta,-u\theta$ imposes the sharp restriction $|vm-un|\le H$. Either sign of each radical is permitted. By Cauchy–Schwarz and (2) this is
$$
                        \ll M^\epsilon/\sqrt{DE}                     \tag{5}
$$
in the central time range.

We need the **union** over ratios. Those with $\max(u,v)\le M^{1/8}$ have disjoint contact strips on the band for large $M$. Distinct fractions are separated by at least $M^{-1/4}$, whereas $m/n$ within a strip differs from $u/v$ by $O(H/M)$. The rest, including any overlaps with the first group, cost (5) even in absolute value. Indeed $u\asymp v$ on a nonempty strip. Fix the more restricted slot and count the other, giving after coefficient weights at most
$$
   O_\epsilon\left(M^{-1/2+\epsilon}
          \left(\frac{1}{\max(D,E)}+\frac{H}{DE M^{1/8}}\right)\right)
$$
per ratio. There are only $M^{o(1)}$ ratios. For all $t$ the same counting argument without the $M^{1/8}$ divisor gives the crude bound $M^{1/16+o(1)}/\sqrt{DE}$.

With $d\mu=\sqrt M W_*(t/R)dt/R$ take
$W_*(v)=\min(|v|^{26},|v|^{-601})$, zero at the origin. This majorizes the smoothed signed kernel up to a constant. The [same pair spacing estimate](../../../research/torus-hardy-coprime.md#excluding-nearby-ratios-at-the-same-time) gives
$$
                  \|G\|_{2}\ll M^{-3/16+o(1)}/\sqrt{DE}
$$
for off-diagonal pairs when $DE\le H^2$. In detail, $O(MH/(DE))$ pairs per ratio occur, and an interval of width $1/R$ contains $O(H M^{o(1)})$ pair frequencies, using the derivative along $vm-un=h$ and summing $1+\sqrt M/|h|$ for the equal ratio. The Fourier transform of $W_*$ decays quadratically, so the squared norm costs at most $M^{1/2+o(1)}H(MH/(DE))M^{-3}$. For $DE>H^2$, or just the diagonal at any divisors, direct counting gives supremum $O(M^{-1/2+o(1)}/\sqrt{DE})$.

On the central time range interpolate (5) with this $L^2$ bound, or use the direct bounds just stated. Outside it use the crude bound. For $M\le R\le M^{1.03}$ the two tails in the 80th power, after taking out $(DE)^{-40}$, cost at most
$$
       M^{1/2+80/16+o(1)}
              \left(M^{-27(1-5/8)}+ M^{-600(1.04-1.03)}\right)
                 \ll 1.
$$
Thus $\|G\|_{80}\ll_\epsilon M^\epsilon/\sqrt{DE}$. For any connected component of $l\ge3$ slots the spanning-tree estimate of the same proof gives the exponent
$$
                (2-l)/4+(l-1)/16+l/320<0
$$
after taking out the divisor factors. This proves its required bound (8) at the enlarged width.

## 4. Why this gives the stated equivalence

Use the old $W$ and the same finite cap $U_N$ in [the inversion](../../../research/torus-hardy-coprime.md#inversion-on-a-finite-block). Averaging $c_0$ preserves positivity and the lower bound of $\Psi$ on $[1/\Lambda,2]$, and commutes with every dilation difference. The averaged signed transform is smooth and compactly supported away from zero by convolution on the log axis. The physical kernel is Schwartz and still vanishes to order 26, justifying $W_*$ above. Since $W_*\le W$, all unmarked slot bounds continue to hold. The new $b$ has strict slack by (1) of [the budget proof](BUDGET.md), including on a small neighborhood of that endpoint. The earlier lower endpoint and block condition $Q=160000>b/a$ are unchanged.

The only other change to that proof is its component estimate (8), just supplied here for the larger width. Its Hölder, divisor and cap estimates (7) and (9) therefore still apply. The same two positive inversions, parity selection and absorption of the arbitrarily small multiple of $U_N$ prove both implications. This proves a wider deletion interval in the signed test. It does not approximate the full disk by keeping only squarefree spectral coefficients without the inverse.

**FINITE-EXACT parameter comparisons.** Run `python3 -B shift_checks.py | diff -u shift_checks.out -` for the [margin checks](shift_checks.out). The intermediate and high derivative comparisons are affine in the logarithm of the divisor, so the two displayed endpoints suffice.
