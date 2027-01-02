# A sharp Gaussian cutoff for an entire post-horizon parity window, marked by the old count

This is a deduction from Plasma's [T1(iii) residue lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L634-L656). It uses the [one-replacement mechanism](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/fair_walk_coupling.tex#L112-L158), not an independent verification of T1. Unlike a simultaneous path coupling, we only test one state and everything following it.

Let $x$ be uniform on any $M$ consecutive nonnegative integers, $s=\lfloor\log_2 M\rfloor$. For the shortcut map $T$ write $K_s$ for the number of odd departures up to time $s$ and $W_{s,r}$ for the **entire next parity word** of length $r$, starting with the parity of $T^s x$. Let $D_{s,r}$ be the total variation distance of their joint law from independent $\mathrm{Bin}(s,1/2)$ and uniform $r$-bit word. Write $\theta=\log_2 3$, $\rho=\theta/2$, and $\Phi$ for the standard normal CDF.

**Theorem.** Uniformly over interval locations and lengths with this $s$, for any fixed $0<\eta<1/2$,
$$
\sup_{r\ge0}\left|D_{s,r}-\Phi\left(\frac{2(r-\rho s)}{\theta\sqrt s}\right)\right|
=O_\eta(s^{-1/2+\eta}).
$$
For $r\le(\rho-\delta)s$ the distance is $O_{\delta,A}(s^{-A})$ for every fixed $\delta,A>0$. Above $(\rho+\delta)s$ it tends to one. The count is retained, **not** the old parity word, which already determines the whole future on a dyadic block.

## Delayed comparison at a single common horizon

Ignore a possible zero start by sliding the interval one place at cost $1/M$. Put $d=\lceil s^\eta\rceil$, $j=s-d$. For $0\le i\le j$, compare experiments with an artificial fair prefix of length $i$ and a real remaining path. At each artificial step, replace the current consecutive interval of length $D$ by the following interval:

* For a zero bit take the exact image of the evens under halving.
* For a one bit the odd image is a progression of step three. Take the entire consecutive interval between its extremes.

Thus the next length is $D/2+O(1)$ or $3D/2+O(1)$. If an interval ever becomes too small to define a branch, use any fallback there. For a fair prefix with $J_i$ ones, except on an event of probability $e^{-\Omega(s)}$, simultaneously for $i\le j$ we have
$$ D_i=M2^{-i}3^{J_i}(1+O(s2^{-s/2})),\qquad D_i\ge 2^{s/2}.$$
Indeed the ideal log length is $\log_2M-(1-\rho)i+\theta(J_i-i/2)$. The fair concentration bound and a union bound put it above $.65s$ at all these steps with exponentially high probability. The product of relative rounding errors is then controlled inductively while the length stays above $2^{s/2}$.

Compare experiments $i$ and $i+1$ given the same prefix. Real parity costs $O(1/D_i)$ to make fair. Conditional on the odd step, the real child is uniform in one class modulo 3 in the new interval. T1(iii) erases that class in the law of $(T^d z,K_d(z))$ at cost $O_B(d^{-B})$, since the child interval has more than $2^d$ elements. At least $d$ steps remain before the count at time $s$ is read. Adding back the known count and applying deterministic evolution gives the desired comparison for **arbitrary** $r$. No requirement that overlapping replacement couplings hold simultaneously: telescope the output laws. The total error is $O_{\eta,A}(s^{-A})$ for every $A$, taking $B$ large enough.

## The critical bank

At stage $j$ there are $d+r$ real bits left. Given the artificial prefix, their TV distance from uniform is at most $2^{d+r}/D_j$ by the parity bijection on a complete block. The ideal ratio is
$$\frac{2^{d+r}}{M2^{-j}3^{J_j}}=\frac{2^{s+r}}{M3^{J_j}}.$$
So for any $b>0$, with $B_s\sim\mathrm{Bin}(s,1/2)$, we have
$$D_{s,r}\le\Pr(\theta B_s< r+b+\theta d)+2^{1-b}+O_{\eta,A}(s^{-A}).$$
Indeed on $\theta J_j\ge r+b$ the real block is close to fair, and a fair continuation of $d$ letters increases $J_j$ by at most $d$. This already proves the below-cutoff rate with $b$ a small positive multiple of $s$.

For the reverse inequality use [the affine offset identity](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/predecessor_local_limit.tex#L70-L116). At fixed $K_s=k$,
$$T^s x=3^k x/2^s+U_s,\qquad 0\le U_s<3^k.$$
In fact $U_s/3^k$ starts at zero and updates by halving and adding at most $1/6$. Hence there are at most $4\cdot3^k$ possible integer endpoints, also bounding the number of different following words. Test the pairs with $\theta k\le r-b$ whose following word is **not** possible there. The actual mass is zero, so
$$D_{s,r}\ge(1-4\cdot2^{-b})\Pr(\theta B_s\le r-b).$$
Taking $b=3\log_2 s$ and applying uniform binomial normal approximation to both estimates proves the theorem, since a threshold shift by $O(d+\log s)$ costs $O_\eta(s^{-1/2+\eta})$. The support argument needs no lower bound on the true mass in a given count class.

## Two consequences

1. The logarithmic restriction in the [elementary clipped transfer](https://github.com/eliottcassidy2000/math/commit/1e394ff4804605f31722b3527f5368bfbdb4c929) disappears under T1. In fact the joint count and rescaled endpoint converge to independent normal and uniform laws uniformly for $r\le c s$ whenever $0<c<\log_2(3/2)$. To see this, put $t=s+r$. Partition the starting interval into blocks of length $2^{s-\lceil3\log_2 s\rceil}$ plus a negligible remainder. On each full block apply the below-cutoff theorem at the smaller prefix horizon with the additional bits included in the suffix. The total count at $t$ is therefore within arbitrary polynomial TV accuracy of a fair binomial, uniformly per block. Couple the rescaled physical position to a uniform variable within its block independently of that count, as in the elementary transfer. For the normalized endpoint correction, the elementary bound $O(2^r(2/3)^s)$ from §2 of that proof uses no $s/4$ restriction and vanishes exponentially in this range. This gives $O_c(s^{-1/2})$ joint Wasserstein error by the binomial CLT (the discarded interval has mass $O(s^{-3})$ and the normalized count is bounded by $\sqrt t$).
2. In the [folded suffix problem](https://github.com/eliottcassidy2000/abstract-structures/commit/f3294d7fe0d643a16605e401c82d7ca194987be9) the fair longest-run law now transfers exactly in probability for all $r\to\infty$ with $r\le(\rho-\delta)s$. The longest horizontal constant run divided by $\log_2 r$ tends to 2. No independence approximation on the level of individual cells is needed.

Neither consequence applies to the prime-gap triangle or a specified infinite Collatz itinerary.
