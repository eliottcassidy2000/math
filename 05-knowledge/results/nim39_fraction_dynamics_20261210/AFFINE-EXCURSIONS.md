# Exact slope maxima, the flip-clock coefficient, and the Terras-time coefficient

Use the ordinary accelerated Collatz affine chain started from a fixed admissible, nonidentity relation $3^jY+e$ with $Y$ Haar. Put $a=|j|$, let $J$ count all departures from level zero before absorption, and write $D=a+\mathbb E J$. Write $H$ for the largest absolute slope exponent visited, $F$ for the number of slope-changing steps through absorption, and $\tau$ for elapsed Terras steps. A departure from zero counts as one slope change. The finite return mean and cost used below follow from the proved drift and finite-set access. [Definitions and return cost](AFFINE-MERGE-TIME.md) · [THM-4581, affine Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

**PROVED.** For each fixed start,
$$
 \lim_{L\to\infty} L\Pr(H\ge L)=D,\qquad
 \lim_{n\to\infty}\sqrt n\,\Pr(F>n)=D\sqrt{2/\pi}.
$$
For the physical clock,
$$
 D\sqrt{3/\pi}\ \le\ \liminf_{n\to\infty}\sqrt n\,\Pr(\tau>n)
 \ \le\ \limsup_{n\to\infty}\sqrt n\,\Pr(\tau>n)\ \le\ D\sqrt{8/\pi}.
$$
THM-4581(7) predicts a physical-clock limit $2D/\sqrt\pi$. The result identifies its factor $D$ in the two embedded observables and localizes the remaining clock problem to holding times at even levels.

## The first high excursion and the stopped sum

The first passage from level $a$ hits $L>a$ before zero with probability $a/L$, and each departure from zero then has chance $1/L$ of hitting $L$ before its return. Count only the first segment that reaches $L$. The conditional probabilities give
$$
 L\Pr(H\ge L)=a+
     \mathbb E\sum_{r<J}\mathbf 1_{\{\text{level }L\text{ has not been hit at the start of excursion }r\}}.
$$
Almost surely the whole path is finite; the indicators tend to one. Domination by $J$ gives the limit.

For the second result we use a stopped-sum calculation. Suppose a nonnegative integer initial cost $X_0$ has tail $c_0 n^{-1/2}+o(n^{-1/2})$, allowing $X_0=0$. Every active excursion then incurs a cost with the same law as $X$, conditionally on its start history, with $\Pr(X>n)\sim c n^{-1/2}$. The event that the excursion is active is known at its start. Write $S_r$ for the previous accumulated cost just before paying active excursion $r$. No independence between $J$ and the costs is needed. Telescoping and conditioning give
$$
 1-\mathbb E z^{S_{\rm total}}
 =1-\mathbb E z^{X_0}+(1-\mathbb E z^X)\,\mathbb E\sum_{r<J}z^{S_r},\qquad 0<z<1 .
$$
The last expectation tends to $\mathbb E J$. Therefore $\Pr(S_{\rm total}>n)\sim(c_0+c\mathbb E J)n^{-1/2}$ whenever the coefficient is positive.

Here is the scalar monotone Tauberian step in this calculation. For an integer $X$, $(1-\mathbb E z^X)/(1-z)=\sum_{n\ge0}z^n\Pr(X>n)$. A tail $c/\sqrt n$ gives $1-\mathbb E e^{-sX}\sim c\sqrt{\pi s}$ by Riemann sums. Conversely if a decreasing sequence $q_n$ has $\sum_n e^{-sn}q_n\sim C s^{-1/2}$, the measures $R^{-1/2}\sum_n q_n\delta_{n/R}$ converge on bounded intervals to $C\,dx/\sqrt{\pi x}$. Indeed tilt by $e^{-x}$ and use $y=e^{-x}$: every polynomial moment converges by the given transform limit, and polynomials approximate continuous functions on $[0,1]$. Untilt on bounded intervals, whose boundaries have zero limiting mass. The averages on $[1-\epsilon,1]$ and $[1,1+\epsilon]$ trap $\sqrt R\,q_{\lfloor R\rfloor}$; first taking integer $R\to\infty$ and then $\epsilon\downarrow0$ gives $C/\sqrt\pi$.

For the embedded flip clock the initial cost is the first hitting time of zero by a simple symmetric walk from $a$ ($0$ if $a=0$). An active excursion costs one departure plus the same walk's first hitting time from 1. Reflection gives first-passage tail $a\sqrt{2/(\pi n)}$ from $a\ge1$: the survival probability is the mass of a centered $n$-step walk in a strip of $2a$ consecutive integers, with $a$ supported parity values, each asymptotic to $\sqrt{2/(\pi n)}$ by the central binomial formula. The stopped-sum calculation gives the stated limit for $F$.

## The odd-level holding time has a universal law

Consider a single positive-level passage from fixed $a\ge1$ to zero and swap the orbits throughout if necessary to use positive signed slope. Given the state just before a jump from an even positive level $i$, its offset $e$ is odd. The two possible new offsets are $(3e+1)/2$ and $(e-3^{i-1})/2$. They have opposite parity because $3^{i-1}\equiv3\bmod4$. The new level is odd and positive in both cases. Thus its arrival offset is odd with conditional probability $1/2$. With an odd arrival the run until the next flip is empty. With an even arrival THM-4581(1d) gives a geometric run of parameter $1/2$ on $1,2,\ldots$, for every odd level and every even offset. Hence the number $R$ of extra holding steps at this next odd level has **exact** conditional law
$$
                \Pr(R=r)=2^{-r-1},\quad r=0,1,2,\ldots .
$$
In particular odd levels following an even departure cost $1+R$, of mean 2. This conditioning is just before the preceding departure, before revealing its direction. The initial visit when the passage starts at an odd level may have a different, uniformly geometric-bounded holding time.

At an even positive level $i$, each visit costs at least 1 and is conditionally dominated by $m_i+G$ with $m_i=v_2(3^i-1)=2+v_2(i)$ and $G$ geometric of mean 2 on $1,2,\ldots$. These bounds use the physical convention of including the outgoing flip. The average reference costs per visit at level $i$ are therefore bounded using
$$
 f_-(i)=\begin{cases}2&i\text{ odd},\\1&i\text{ even},\end{cases}\qquad
 f_+(i)=\begin{cases}2&i\text{ odd},\\m_i+2&i\text{ even}.\end{cases}
$$
The spatial means are $3/2$ and $4$. Indeed $\sum_{i=1}^h(f_+(i)-4)=-\mathrm{wt}_2(h)-(h\bmod2)$ since $\sum_{i\le h}v_2(i)=h-\mathrm{wt}_2(h)$.

## Comparing physical time with the embedded walk

Fix $a\ge1$ and let $N$ be the embedded first passage from $a$ to zero. For every fixed $\epsilon>0$, outside a set of probability $o(n^{-1/2})$, simultaneously for $q\le n\wedge N$,
$$
                 (3/2)q-\epsilon n\ \le\ V(q)\ \le\ 4q+\epsilon n,
$$
where $V(q)$ is the physical cost of the first $q$ positive-level visits. The exceptional probability is uniform over the initial offset.

For the random holding times, the odd-level extra costs following even departures have the same geometric-on-zero distribution conditional on every preceding pre-jump state. In their order of occurrence they can be extended after absorption by fresh copies, giving the usual independent geometric sequence for the purpose of bounding its partial sums. The decision to sample each such variable is made before the preceding even-level departure, which always reaches a positive odd level. At each even-level entrance the uniform stochastic domination allows a coupling to a fresh geometric upper mark: use a conditional uniform rank inside the atom of the observed holding cost and the geometric quantile. The mark then has its fixed law given prior history and dominates the excess above $m_i$. Marks in this sequence can likewise be extended after death. The two sequences need not be independent of each other or of the walk. Each has an exponential moment, so Chernoff bounds and a union over $q\le n$ make their maximum centered partial-sum error $\le\epsilon n/4$ except with exponentially small probability for fixed $\epsilon$. The exceptional starting visit has a uniform exponential tail. The sum of $f_-$ differs from $(3/2)q$ by at most one, by alternation of level parity.

For the upper spatial cost, put $g=f_+-4$ at positive levels and solve $A(i)-(A(i-1)+A(i+1))/2=g(i)$ with $A(0)=A(1)=0$. The first differences are $A(i+1)-A(i)=-2\sum_{h\le i}g(h)=O(\log(i+2))$. On a walk of $n$ steps from fixed $a$, the martingale differences of the compensated $A$ process stopped at zero are bounded by $C_a\log(n+2)$. By Azuma's inequality its maximal absolute value exceeds $\epsilon n/4$ with probability $O(n\exp(-c_{a,\epsilon}n/\log^2(n+2)))$. The walk itself stays below $a+\sqrt n\log(n+2)$ up to time $n$ outside an event of superpolynomially small probability, by the same inequality with unit increments and a union bound. At the resulting levels $|A(i)|=O_a(\sqrt n\log^2(n+2))$. The compensated identity now bounds $\max_{q\le n\wedge N}|\sum_{l<q}g(i_l)|$ by $\epsilon n/2$ with the required exceptional probability. Combining the holding and spatial estimates proves the displayed clock comparison (rescaling $\epsilon$ as necessary).

Consequently, uniformly in the starting offset at level $a$,
$$
 a\sqrt{3/\pi}\ \le\ \liminf_{t\to\infty}\inf_e \sqrt t\,\Pr_{a,e}(V(N)>t)
 \ \le\ \limsup_{t\to\infty}\sup_e \sqrt t\,\Pr_{a,e}(V(N)>t)
 \ \le\ a\sqrt{8/\pi}.
$$
For the lower comparison take $n=\lceil t/(3/2-2\epsilon)\rceil$ and use $N>n$. For the upper comparison take $n=\lfloor t/(4+2\epsilon)\rfloor$ and use $N\le n$. The discarded probability is $o(t^{-1/2})$ and the reflection tail for $N$ is explicit. Let $\epsilon\downarrow0$.

Finally, split off all time at level zero, including the outgoing departures. Its total expectation is finite by the return-cost estimate in the companion proof, so its tail at $\epsilon t$ is $O_\epsilon(t^{-1})$. For the remaining positive-level passages use stochastic lower and upper envelopes. For example choose an upper constant $c>\sqrt{8/\pi}$; for sufficiently large integer $t_0$ the tail $c/\sqrt t$ at $t\ge t_0$ and the value 1 earlier dominate every passage tail from 1. For $c<\sqrt{3/\pi}$, use the lower envelope $c/\sqrt{\max(t,t_0)}$, with $t_0$ chosen sufficiently large. Initial passages from level $a$ use the same envelopes scaled in the tail by $a$. Conditional randomized ranks within atoms couple each actual cost to both envelope costs. Each envelope has its specified law given the whole previous history, while the number of active excursions remains the actual $J$. The stopped-sum limit therefore gives coefficient $c(a+\mathbb E J)$ for the corresponding dominating or dominated total. Sending the envelope constants to their respective endpoints and the clock-splitting fraction $\epsilon$ to zero gives the bounds for $\tau$.

## An exact tail coefficient for the Hamming weight of a finite Nim edit

**PROVED.** Fix a nonzero finite raw XOR mask $d$ of length $k$ and let $S=Q(X)\oplus Q(X\oplus d)$ for Haar $X$. Conditional on the low raw residue $a$ of $X$ modulo $2^k$, put $a'=a\oplus d$, $m=m_k(a)$, $m'=m_k(a')$, $b=T^k(a)$ and $b'=T^k(a')$. The two future arithmetic inputs are $3^m z+b$ and $3^{m'}z+b'$ with $z$ Haar. Taking the former as the new Haar base gives the admissible chain start $(j,e)=(m'-m,b'-3^{m'-m}b)$. Let
$$
       D_d=2^{-k}\sum_{a<2^k}\big(|m'-m|+\mathbb E_{j,e} J\big).
$$
Each mismatched future parity bit is exactly one embedded flip and the first $k$ bits contribute a bounded weight. The finite mixture of the flip-clock asymptotics yields
$$
       \lim_{n\to\infty}\sqrt n\,\Pr(\mathrm{wt}_2(S)>n)=\sqrt{2/\pi}\, D_d.
$$
In fact the initial affine sections cannot already be identical by the strict two-bit delay for finite edits. In particular $D_d>0$. The physical time to the identity also gives the index of the last changed bit, with the initial $k$-bit shift: the final entrance to $(0,0)$ is a flip from level 1 since nonzero translations at level zero keep a nonzero offset until departure. Thus the physical-clock liminf and limsup bounds transfer to $\ell(S)$ with the same $D_d$. A uniform bound $D_d\ll\sqrt k$ and the corresponding two-parameter length estimates follow from physical-time contraction. [Finite-edit scale and moments](EDIT-SCALE.md) · [Strict delay](EDIT-MASS.md)
