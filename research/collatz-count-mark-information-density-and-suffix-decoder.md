# How many bits of the old odd count does the next parity word reveal?

We use [Plasma T1(iii)](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L634-L656) as a premise. Start uniformly on any interval of $M$ consecutive positive integers. Write $s=\lfloor\log_2 M\rfloor$, $K$ for the number of odd departures in $s$ shortcut Collatz steps, $W$ for the **next** $r$ parity bits, $p_k=2^{-s}\binom sk$, and $\theta=\log_2 3$. Use bits throughout.

Take **any function** $F=f(K)$, possibly changing with $s,r$; write $b_a=\sum_{f(k)=a}p_k$ and $A_k=\log_2(b_{f(k)}/p_k)$. If $P_f$ is the physical law of $(F,W)$ and $Q_f(a,w)=b_a2^{-r}$, then under the physical sample for every fixed $1\le p<\infty$,
$$
\log_2\frac{P_f(F,W)}{Q_f(F,W)}
=(r-\theta K-A_K)_+ + O_{L^p}(1).
\tag{1}
$$
The error has uniformly bounded $p$-th moment over $M\ge2$, all interval locations, $r\ge0$ and all marks. This refines leading-scale entropy estimates: it sees the logarithmic effect of forgetting the mark. It is not a uniform pointwise estimate or an exponential-moment assertion.

For $F=K\bmod m$, set $R=\max(1,\sqrt s/m)$. Then
$$
D_{\rm KL}(P_f\Vert Q_f)=\mathbb E_{B\sim\operatorname{Bin}(s,1/2)}(r-\theta B-\log_2 R)_++O(1).
\tag{2}
$$
In particular if $r=\theta s/2+c\sqrt s+O(1)$, then
$$
I(K;W\mid K\bmod m)=\Phi(2c/\theta)\log_2 R+O(1).
\tag{3}
$$
Here $m=1$ gives the ordinary mutual information. The fraction of the old count entropy revealed by the future goes from zero to one on the Gaussian scale.

## 1. Stop a variable number of steps short

Use the artificial-prefix construction of [the Gaussian window proof](https://github.com/eliottcassidy2000/math/commit/9e77f8fe20802a456880ad96e0c26ceb955b9f12), keeping the full count for now. For $1\le d\le s/2$ replace the first $s-d$ steps by fair bits, keeping the even child interval or filling the odd progression to its full interval. Discard prefixes failing the simultaneous length estimate there: the exceptional probability is $O(e^{-c_0 s})$ for an absolute $c_0>0$. At prefix length $i$ with $j$ ones the remaining length is comparable to $M2^{-i}3^j$ and at least $2^{s/2}$ on this good set (use the proof's $.65s$ log margin). Run the last $d$ steps and the following word literally. The resulting subprobability $P_d$ on $(K,W)$ satisfies for every fixed $B>0$
$$
\|P-P_d\|_1\ll_B d^{-B},\qquad
P_d(k,w)\ll \frac{(d+1)3^d}{\sqrt{s}}\left(3^{-k}+2^{-r}\right).
\tag{4}
$$
Here and below $Q(k,w)=p_k2^{-r}$ and $P$ denotes the full-mark physical law. For the first bound, after replacement at step $i+1$ allow $t=\min(s-i-1,\lfloor s/3\rfloor)$ steps for T1(iii) to erase the odd class. Its output keeps endpoint and count, so arbitrary deterministic continuation is free. The sum of $O_{B'}(t^{-B'})$ over $i<s-d$ is $O_B(d^{-B})$ with $B'>B+2$. Parity rounding and exceptional-prefix costs are exponentially small. This uses a different delay at each step.

For the second bound, fix an artificial prefix with $j$ ones. Its interval length is comparable to $2^d3^j$. At remaining count $k-j$ the endpoint is $3^{k-j}z/2^d$ plus an offset in $[0,3^{k-j}]$ by the affine identity. So it ranges over an interval of length $O(3^k)$; the word requires one residue modulo $2^r$. Each endpoint has at most $2^d$ preimages, one per remaining parity string. Divide by the interval length and sum over $k-d\le j\le k$, using the fair prefix binomial atom bound $O(1/\sqrt s)$.

## 2. Full information density

Write $Z=(2K-s)/\sqrt s$ and $H_k=(r-\theta k)_+$. Each initial parity string occurs once or twice, so $P_K(k)\le 2p_k$ and $Z$ has uniform Gaussian tails. Stirling's bounds give $p_k\ge c\,2^{-C Z_k^2}/\sqrt s$ including endpoints (use the bounded ratio of binary entropy deficit to squared bias).

Outside physical probability $O_B(d^{-B})$, $P(k,w)\le2P_d(k,w)$: sum on the set where this fails. Thus the positive excess of $\log_2(P/(p_k2^{-r}))$ over $H_k$ is at most $C(d+1+Z_k^2)$ off that exceptional set. This gives bounded moments of all fixed orders by varying $d$; explicitly the excess is deterministically at most $s+\theta s$ since $p_k\ge2^{-s}$, so choose $d$ a sufficiently small constant times the tested tail height, rounding down. For the opposite tail, at count $k$ at most $\min(2^r,4\cdot3^k)$ words occur by the same affine bound on the original interval. The physical mass with log ratio below $H_k-u$ is at most $4p_k2^{-u}$ in that layer. This proves (1) with full marks.

## 3. A bounded-error decoder on the low side

Let $L=\{\theta K<r\}$ and $k_*(w)$ be the smallest count with $P(k,w)>0$. On $L$, the nonnegative error $D=K-k_*(W)$ has bounded moments of all fixed orders, counting zero off $L$.

Indeed if $D\ge t$ at count $k$, at most $C3^{k-t}$ words are possible by summing the smaller supports. Restrict $|Z|\le t$ and apply (4) with $d=\lfloor t/2\rfloor$ for $2\le t\le s$. Summing over $O(1+t\sqrt s)$ count layers bounds the probability by
$$
O_B(t^{-B})+O(e^{-c_1t^2})+O((t+1)^2 3^{-t/2}).
$$
This decoder is a support argument, not an efficient proposal to compute the minimum.

Consequently on $L$ the posterior cost $-\log_2 P(K\mid F,W)$ has bounded moments too. For cost $>u$ with $D\le u$ there are at most $\lfloor u\rfloor+1$ candidates per observed pair, each of conditional probability below $2^{-u}$. Add the decoder tail.

## 4. Forgetting an arbitrary mark

On $L$ the chain rule gives
$$
\log_2(P_f/Q_f)=\log_2(P/Q)-A_K-\log_2 P(K\mid F,W).
$$
This gives (1) before the positive part. The negative log tail of any likelihood ratio under its own law is at most $2^{-u}$ at depth $u$, which permits the positive part by the Lipschitz property.

On $L^c$, let $P^+$ denote the physical submeasure there and $P_f^+$ its projection. The $p$-th positive log moment of $P_f^+/Q_f$ under $P_f^+$ is bounded by that of $P^+/Q$ under $P^+$ by convexity of $x(\log_2^+x)^p$ and projection. This is bounded by §2. Replacing $P_f^+$ in the numerator by $P_f$ costs an extra log whose tail under $P_f^+$ is at most $2^{-u}$ by summation. The negative tail is already controlled, proving (1).

## 5. Residue marks and loss of information

Uniformly in $m\ge1$, $b_{k\bmod m}\le C(1/m+1/\sqrt s)$ by summing a unimodal mass along an arithmetic progression (compare the two monotone tails to disjoint blocks of $m$ sites, retaining the nearest sites separately). Conversely $b_{k\bmod m}/p_k\gg R$: if $m\le\sqrt s$ the central interval of radius $\sqrt s$ contains $\gg\sqrt s/m$ representatives each of mass $\gg1/\sqrt s$; otherwise use the point itself. Thus $A_K=\log_2 R+O(1+Z^2)$.

Taking expectations in (1) gives (2) first with the physical count. To replace it by the fair count, the [post-horizon proof](https://github.com/eliottcassidy2000/math/commit/9e77f8fe20802a456880ad96e0c26ceb955b9f12) at $r=0$ gives superpolynomial TV accuracy. The integrand oscillates by at most $\theta s$, regardless of $r$.

Subtract (2) from the full-mark formula. By the KL chain rule this gives conditional mutual information plus $D(P_K\Vert p)-D(P_F\Vert b)$, which is between zero and one bit by domination. In the critical window the difference of the two positive parts averages to $\Pr(\theta B<r)\log_2 R+O((1+\log_2 R)^2/\sqrt s)$ by the maximum binomial atom. Normal approximation now proves (3). No assertion on individual descent is implied.
