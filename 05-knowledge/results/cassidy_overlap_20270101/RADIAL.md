# A uniform overlap at the resolution scale and a lower bound at the full width

**PROVED.** Work with the actual [spectator probability](../../../research/torus-hardy-spectator.md#probability-and-complement) $P$ on the cap $\mathcal H_X$ with $X=C^n$, $C$ [Cassidy's constant](../../../research/torus-cassidy-constant.md#the-named-constant). Write $u=1+\lfloor\log_2 n\rfloor$, $p=2u-2$, $b=\lfloor n/u\rfloor$. For a law $Q$ on the cap and a positive width function $W$, let $QK_W$ be the law after keeping $M$ and replacing the radius by
$$
             t+\frac{V W(M,t)}{\sqrt M},
             \qquad V\text{ uniform on }[-1,1].
$$
Use the full displaced law, including any mass outside the cap. Write $\mathcal O(Q,W)=1-\|Q-QK_W\|_{\rm TV}$, where total variation of probability measures is half the $L^1$ distance of the densities. In the coordinate $y=t\sqrt M$ the width is exactly $W$. Then
$$
 \boxed{\quad
   \mathcal O(P,1/\sqrt p)\ \ge\ \frac{13\sqrt2}{12\pi}-o(1).
        \quad}                                                       \tag{1}
$$
The constant is about $0.488$. For $W=c/\sqrt p$ with $c\to0$ the overlap tends to one.

For the [original width](../cassidy_bias_20261231/PACKETS.md#where-a-positive-exponent-would-put-the-probability) $W_*=M^{1/2-\delta}$, with $\delta=0$ below $M=2$,
$$
 \boxed{\quad
   \mathcal O(P,W_*)\ \ge\
        \left(\frac{13\sqrt2}{12\pi}-o(1)\right)
               X^{-15/56}/\sqrt p .
        \quad}                                                       \tag{2}
$$
There is a stronger exponent when the disk maximum grows. Along any sequence with $\log\|S\|_\infty/\log X\to\sigma\ge0$ on these caps,
$$
  \mathcal O(P,W_*)\ge X^{-B(\sigma)-o(1)},\qquad
  B(\sigma)=
   \begin{cases}
      (15-20\sigma)/56,&0\le\sigma\le1/20,\\
      1/4,&1/20\le\sigma\le81/832,\\
      1-208\sigma/27,&81/832\le\sigma\le297/2945 .
   \end{cases}                                                      \tag{3}
$$
The last endpoint uses [the angular resonance bound](../../../research/torus-hardy-angular-resonance.md). At that endpoint $B=657/2945$, still larger than $2\sigma$ by $63/2945$. The [narrower displacement](WIDTH.md#a-narrower-overlap-test) cuts the gap there to $281/182590$. A uniformly positive overlap at $W_*$ is **OPEN**.

The main gains are an estimate for the derivative of the **amplitude** of a high power, and retaining the actual bandwidth and radius of a disk peak when deleting small primes. The first gains a square root of the order over a direct derivative of the product. The second restricts the true displacement width on almost all the biased mass.

## Boundary control without changing phases

Use $f$, the original disk sum kept on squarefree products of split primes greater than $b^4$. Its summands are
$$
             \phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m),\qquad e(v)=e^{2\pi i v}.
$$
In $y$ the measure $d\mu=\sqrt M\,dt\,dM/M$ is $dy\,dM/M$. Write $A_p=\int_{\mathcal H_X}|f|^p d\mu$ and $dQ=|f|^p d\mu/A_p$ on the cap. By [the product approximation](../cassidy_bias_20261231/PACKETS.md#where-a-positive-exponent-would-put-the-probability), $\|P-Q\|_{\rm TV}=O(1/u)$. Thus any constant-scale TV estimate for $Q$ transfers to $P$ since every common displacement kernel contracts TV. We will apply this only before decreasing the overlap by a power of $X$.

The unit label and $\phi(1)=1$ give $A_p\gg 4^p X/p$, by taking $|M-1|<1/p$ and using smoothness. At $M<b^4/2$ the unit is the only possible term, of constant modulus in $t$. For $b^4/2\le M\le X^{2/3}$ let $J_M=[M,X/\sqrt M]$. Enlarging each such interval by 1 in $t$ at both ends adds $o(A_p)$ to the integral of $|f|^p$.

Indeed on the added strips keep $t$ fixed and put $M'=M-10j$ for any integer $1\le j\le b$. Then $(M',t)$ is inside the cap for large $n$. At the upper endpoint this follows from the derivative of $X/\sqrt M$, of magnitude at least $1/2$ throughout. The phases are unchanged. The derivative in $M$ at fixed $t$ is $O(M^{-3/4})$ by summing the derivatives of the smooth weights and using $\sum_{m\le z} r_2(m)=O(z)$. Hence the change in $f$ is $O(b^{-2})$. Where $|f|\ge1$ the cost in the $p$th power is $1+o(1)$. For fixed $M'$ the images of the lower strips are disjoint over $j$, and so are the images of the upper strips by the same derivative bound. The measures change by bounded factors. Averaging over $j$ bounds this part by $O(A_p/b)$. The integral where $|f|<1$ costs at most the volume of the strips, $O(X^{1/3})$. This proves the enlargement assertion including where the original intervals are arbitrarily short.

## Bounding the radial derivatives

On $M\ge b^4/2$ let
$$
    F(M,y)= e(-\xi_0 y) f(M,y/\sqrt M),\qquad
    \xi_0=(\sqrt2+1/\sqrt2)/2,\qquad
    \Omega=1/(2\sqrt 2).
$$
All frequencies of $F$ lie in $[-\Omega,\Omega]$. Primes on $F$ denote $y$ derivatives. On the region $J_M$ enlarged by $1/2$ we have
$$
             \|F''\|_p \le (\pi^2/2+o(1)) A_p^{1/p}.               \tag{4}
$$
For a direct proof use the absolutely convergent Fourier series
$$
 z^2=1/3+(4/\pi^2)\sum_{k\ge1}(-1)^k\cos(\pi k z)/k^2,
                          \qquad |z|\le1 .
$$
Two integrations by parts give the coefficients. Their absolute sum is one by evaluation at 1. With $z=\xi/\Omega$ the multiplier $-(2\pi\xi)^2$ is therefore a signed sum of translates in $y$ by $\pm k/(2\Omega)$ of total absolute cost $4\pi^2\Omega^2=\pi^2/2$. Keep the terms with $k\le\Omega\sqrt M$. Each retained translate acts on its own subset of the bands and lands inside the enlargement by 1. Apply Minkowski and the enlargement estimate. The omitted tail is $O(M^{-1/4})$ pointwise by the absolute band bound $O(M^{1/4})$. Its norm is $o(A_p^{1/p})$ since $M\ge b^4/2$, the volume is $O(X\log X)$ and $(p\log X)^{1/p}=O(1)$.

Choose a smooth cutoff $\chi$ between zero and one, equal to one on the original $y$ intervals and vanishing at distance 1 or greater, with bounded first two derivatives. Put $h=\chi |F|^p$ on the large bands and zero elsewhere. The cutoff can be the product of left and right smooth steps moved outwards. Use also a larger cutoff $\psi$ of the same kind equal to one on the support of $\chi$ and vanishing at distance 2 or greater from the original interval. All these supports lie in the enlargement by $1/2$ in $t$. Integrals over these bands below are with $dy\,dM/M$.

For $R=|F|$ the pointwise identity almost everywhere is
$$
  (R^p)''=
    pR^{p-2}\Re(\bar F F'')+
    pR^{p-2}|F'|^2+p(p-2)R^{p-2}(R')^2.
$$
The two last terms dominate $p(p-1)R^{p-2}(R')^2$. Integrate against $\psi$ and move the two derivatives on the left onto $\psi$. Hölder and (4) give
$$
             \int \psi R^{p-2}(R')^2
                  \le \frac{\pi^2/2+o(1)}{p} A_p .
$$
Cauchy–Schwarz then bounds $\int_{\operatorname{supp}\chi}|(R^p)'|$ by $(\pi/\sqrt2+o(1))\sqrt p\,A_p$. In $h''$ the terms differentiating the cutoff cost $O(\sqrt p\,A_p)$. Of the remaining terms only the one containing $F''$ can be negative. Bound its absolute integral by Hölder and (4). Since the integral of $h''$ vanishes, its absolute integral is twice the negative part. In sum,
$$
  \int |h'|\le(\pi/\sqrt2+o(1))\sqrt p\, A_p,\qquad
  \int |h''|\le(\pi^2+o(1))p\, A_p.                                \tag{5}
$$

## From derivatives to actual overlap

For the large bands $h/A_p$ differs from the unextended density of $Q$ by $o(1)$ in $L^1$. On the small bands the density is constant on each $y$ interval, and only $1/2\le M\le2$ contributes. Translating those intervals by bounded amounts costs $O(4^p/A_p)=o(1)$ in $L^1$.

For $0\le s\le1$ displace $y$ by either sign of $s/\sqrt p$ with equal probabilities. By the first derivative estimate the TV distance is at most $\pi s/(2\sqrt2)+o(1)$. By the second derivative estimate it is at most $\pi^2s^2/4+o(1)$, since the centered second difference is the integral of $h''$ against a triangular weight of mass $s^2/p$. All errors are uniform in $s$, also after replacing $Q$ by $P$.

Let $d=\sqrt2/\pi$. The overlap with this two-point displacement is therefore at least
$$
       \max(0,1-\min\{s/(2d),s^2/(2d^2)\})-o(1).
$$
For uniform displacement average in $s$ using convexity of TV. From 0 to $d$ the resulting area is $5d/6$, and from $d$ to $2d$ it is $d/4$. Since $2d<1$, this proves (1). At width $c/\sqrt p$ for $0<c\le1$ the quadratic bound alone gives TV at most $\pi^2 c^2/12+o(1)$.

The following comparison does not subtract an absolute $o(1)$ error **after** rescaling. If $1/\sqrt p\le W_*\le B$ on a set $E$ of $P$-mass $1-o(1)$, then as measures
$$
                PK_{W_*}\ \ge\ (B\sqrt p)^{-1}
                               (P|_E)K_{1/\sqrt p}.
$$
The overlap between $P$ and $(P|_E)K_{1/\sqrt p}$ loses at most $P(E^c)$ from (1), by integrating the minimum of the two densities. Since $B\sqrt p\ge1$, (1) thus gives a lower bound $(13\sqrt2/(12\pi)-o(1))/(B\sqrt p)$ for the original overlap.

## Keeping the scale of a large disk value

The following step strengthens an exponent comparison by retaining both coordinates of a point selected under $P$. Put $\theta=27/208$. Along a subsequence at exponent $\sigma>0$, on a set of $P$-probability $1-o(1)$ there exists an integer $d=X^{o(1)}$ for which
$$
                 |S_{M/d}(\sqrt d\,t)|\ge X^{\sigma-o(1)}.         \tag{6}
$$
In particular, with $m=\log_X M$ and $r=\log_X t$,
$$
        m\ge4\sigma-o(1),\qquad
        r\ge\max\{m+2\sigma,\sigma/\theta\}-o(1).                   \tag{7}
$$
The first two constraints follow from [the absolute and short-radius bounds](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs). The last follows from [the radius estimate for the band](../cassidy_bias_20261231/CAP.md#the-longer-divisor-variable).

To see (6), use the [cap-preserving Euler comparison](../../../research/torus-hardy-positive.md#two-norms-and-a-common-dilation-estimate) in both directions. Write $f=\sum_d c_d d^{-3/4}V_d S$ and $S=\sum_d c'_d d^{-3/4}V_d f$ with $V_d S(M,t)=S_{M/d}(\sqrt d\,t)$. For $a=1/\log n$ the two absolute series satisfy
$$
       \sum_d (|c_d|+|c'_d|)d^{-3/4+a}
                          \le \exp(O(n/u^2)).
$$
Indeed above $b^4$ all corrections start at the second power of the prime with bounded coefficient growth. For split primes the quotient is $(1+2z)(1-z)^2$ or its inverse. The primes through $b^4$ cost a logarithm of the product bounded by $O(\sum_{\ell\le b^4,\ \ell\ {\rm prime}}\ell^{-3/4+a})=O(b/\log b)$ because $\ell^a$ is bounded here. This elementary prime count follows by bounding the product of the primes in $(k,2k]$ by $\binom{2k}k\le4^k$ and summing dyadic intervals.

Discard $d>\exp(n/\sqrt u)$ in the first series. By contraction at order $p$ and the second series, the discarded part has $L^p$ norm at most
$$
            \exp(-a n/\sqrt u+O(n/u^2))\|f\|_p=o(\|f\|_p).
$$
Its absolute value exceeds $|f|/2$ on a set of $Q$-mass $o(1)$ by the definition of $Q$. Also $|f|\ge X^{-2/p}\|f\|_p$ with $Q$-probability $1-o(1)$ by the volume bound. Here $\|f\|_p=X^{\sigma+o(1)}$ by [the cap maximum comparison](../../../research/torus-hardy-spectator.md#tracking-the-exponent-at-each-cap). The retained series has absolute coefficient sum $X^{o(1)}$, so at least one retained point gives (6). The probability transfers to $P$ by the initial TV comparison. This argument uses the discarded tail's **relative norm**. A pointwise upper bound of the form $X^{o(1)}$ on the total Euler cost alone would allow motion by a fixed power.

## Optimizing the width

The [original displacement exponent](../cassidy_bias_20261231/PACKETS.md#a-pointwise-square-sum) for $M\ge2$ gives
$$
 \log_X W_* =
 \begin{cases}
 (35m+10r)/112,&r\le 7m/6,\\
 (m+2r)/8,&7m/6\le r\le3m/2,\\
 m/2,&r\ge3m/2.
 \end{cases}
$$
For fixed $m$ the maximum allowed by $r+m/2\le1$ occurs at $r=1-m/2$. As a function of $m$ it is $m/2$ through $1/2$, then $1/4$ through $3/5$, then $(15m+5)/56$ through $2/3$. Its unconditional maximum is $15/56$, proving (2). By (7) the upper bound for $m$ on almost all the biased mass improves to
$$
         m\le \min\{2(1-2\sigma)/3,2(1-\sigma/\theta)\}+o(1).
$$
Substitution proves (3). The [rational checker](radialcheck.py) evaluates the transition points and the remaining gap in [the output](radialcheck.out). Run `python3 -B radialcheck.py | diff -u radialcheck.out -` here.

## A limit of the bandwidth argument

The square root of the order in (1) cannot be removed using frequency support alone. Take the two positive frequencies $1,5/4$ in a period of length 4. The normalized density of $|e(y)+e(5y/4)|^p$ is proportional to $|\cos(\pi y/4)|^p$. It puts mass $1-o(1)$ within distance $a_p/\sqrt p$ of zero modulo 4 for any $a_p\to\infty$ with $a_p/\sqrt p\to0$, by the Gaussian upper bound for cosine near zero and the lower integral on $|y|\le1/\sqrt p$. For any width $w_p\le1$ with $w_p\sqrt p\to\infty$, take $a_p=\sqrt{w_p\sqrt p}$. The displaced law puts at most $O(a_p/(w_p\sqrt p))=o(1)$ mass there. Thus the overlap tends to zero. These two frequencies give a test of the analytic mechanism only. They do not implement the squarefree disk coefficients. The next missing input is arithmetic control over the replication or spread of high values across many resolution lengths.
