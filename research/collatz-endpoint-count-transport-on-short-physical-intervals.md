# Joint Collatz endpoint/count transport on every interval of length 2^(t−o(t/log t))

Let $T(x)=(3x+1)/2$ on odds and $x/2$ on evens, $K_j$ the number of odd departures to time $j$. For integers $a\ge0$, $1\le M\le2^t$, draw $x$ uniformly from $[a,a+M)\cap\mathbb Z$. Put $s=\lfloor\log_2 M\rfloor$, $r=t-s$, and define
$$Z_t=(2K_t-t)/\sqrt t,\qquad Y=(2^t T^t x/3^{K_t}-a)/M.$$
For $r\le s/4$, uniformly in $a,M$, the joint law satisfies
$$
W_1\big(\mathcal L(Z_t,Y),\ N(0,1)\otimes{\rm Unif}[0,1]\big)
\ll \sqrt{(r+1)\log(t+2)/t}.
$$
Use the sum metric. In particular **$r=o(t/\log t)$ suffices**, not just $r=o(\sqrt t)$. Neither alignment nor a bound on $a$ is necessary. This is a finite horizon assertion about a cohort, not convergence of any individual trajectory.

The useful source observation is [the affine offset at a fixed count and target](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/predecessor_local_limit.tex#L70-L116). We use that identity only, not a fixed-target asymptotic. Large [synchronized fibers](https://github.com/eliottcassidy2000/math/blob/58a56cad690bccbe873ea451a502a0043ba078ee/research/collatz-six-step-binary-merge-forces-normalized-height-fibers.md) are allowed.

## 1. Transfer rare suffix events without fresh parity

Write $A_j=T^j x-3^{K_j}x/2^j$. This nonnegative offset is determined by the first $j$ parity letters and updates by $A\mapsto A/2$ or $(3A+1)/2$. Every parity word of length $s$ corresponds to one residue modulo $2^s$, by lifting the input by $2^j$ to flip just the next parity in the length-$(j+1)$ word. Under fair bits $E A_s=s/4$ by the update. On our interval every word has probability at most twice the fair probability. Hence $E A_s\le s/2$ and, except with probability $O(e^{-c s})$, $.4s\le K_s\le .6s$.

For **each** count $k$, choose any event in the next $r$ parity letters of fair mass at most $p$. The actual probability of the event selected by $K_s$ is
$$\ll e^{-cs}+(s+1)\sqrt p.$$
Indeed take $p>0$ and $1\le B\le3^{.4s}$. Discard $A_s>B$ at cost $\le s/(2B)$. At a central $k$, the possible endpoints $z=T^s x$ lie in an interval of length $\le2\cdot3^k+B\le3\cdot3^k$. Since $2^r\le3^{.4s}$, periodicity of the parity test gives at most $O(p3^k)$ eligible integers $z$, including any incomplete period by bounding with a full one. At each fixed $(z,k)$, the offset inequality places $x$ in an interval of length $B2^s/3^k$. Thus there are at most $1+B2^s/3^k\le2B2^s/3^k$ starts there, using $.6\log_2 3<1$. Multiply and divide by $M$ and sum the counts. Take $B=p^{-1/2}$; for nonempty events use the actual maximum mass, at least $2^{-r}$, so this is admissible. The zero case is immediate. The event need not be a count test.

For $r>0$ apply this to the two-sided sign-sum tail $p\le2\exp(-u^2/(2r))$ (or its exact discrete mass). Integrating the minimum of one and the bound, up to $r$, yields
$$ E|2(K_t-K_s)-r|\ll\sqrt{r\log(t+2)}.$$
At $r=0$ the cost is zero. The same proof works for the maximum absolute centered partial sum of the suffix by the exponential maximal inequality.

## 2. Restore the physical endpoint

Write $D_j=A_j/3^{K_j}$. Its recursion is $D_{j+1}=D_j/2+{\bf1}_{\rm odd}/(6\cdot3^{K_j})$. Under fair bits $E D_s=((2/3)^s-2^{-s})/2$ and $E3^{-K_s}=(2/3)^s$. Twice domination on the physical interval and monotonicity of $K_j$ therefore give
$$0\le E[Y-(x-a)/M]\le E[D_s+(2^r-1)3^{-K_s}/3]\ll 2^r(2/3)^s.$$
This is exponentially small in our range.

## 3. Decouple position and prefix count

Take $d=\lceil3\log_2(t+2)\rceil$, assuming $s>2d$ (otherwise adjust the absolute constant for bounded $t$). Split the interval into consecutive full blocks of length $2^{s-d}$ and a remainder of relative size at most $2^{-d}$. On each full block the first $s-d$ letters are precisely fair. Replace the normalized position by an independent uniform point in that block scaled to $[0,1]$, costing at most $2^{-d}$. Couple the first $s-d$ centered count to a common standard Gaussian independently of this new position within the block. The standard Wasserstein CLT for Rademacher sums gives error $O(t^{-1/2}+(r+d)/t)$ after accounting for the variance change. For completeness the rate also follows by the one-dimensional Stein identity: for a Lipschitz-one test the Gaussian Stein solution has bounded second derivative; remove each summand in $E[Wf(W)]$ and Taylor expand about the leave-one-out sum to compare with $Ef'(W)$ at cost $O(1/\sqrt{s-d})$.

On the remainder use independent Gaussian and uniform position within that piece, costing $O(2^{-d}\sqrt t)$ in aggregate. The resulting continuous position is uniform on the whole interval after scaling and independent of the Gaussian. The last $d$ of the first $s$ signs cost $O(\sqrt{d/t})$ by twice domination over the whole original interval. Now add §§1–2. This proves the claim.

## Exact checks and limits

For every $4\le t\le14$, $1\le r\le t-3$ and each aligned window $x=j2^s+b$ inside $[0,2^t)$, $s=t-r$, a direct integer replay checked $E A_s=s/4$ on each such full block and the fixed-$(k,z)$ bound at $B=2$. That is 8,166 windows, 327,696 starts, 128,042 nonempty clipped bins. The test used $2^s z-3^k x$ as the integer **numerator**, clipping at $2^{s+1}$, not at 2. Some tested parameters extend beyond the asymptotic range, as the spacing bound itself needs no central-window condition.

The logarithm comes from charging the possible prefix counts separately. The theorem does not establish independent suffix bits, a uniform conditional local limit for individual endpoint fibers, or sufficiency of every sublinear $r$.
