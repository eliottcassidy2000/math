# Averaging strict arrival widths: a shorter exponent bank and bounded moment corrections

Use the [strict arrival convention](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/strict_arrivals.tex#L1-L42) for the shortcut Collatz map at target 1. Fix a residual length $r$ and average over **any contiguous bank** of $G$ width exponents $g\ge\lceil r/15\rceil+3$. Define the pooled measure
$$
\mu(h)=G^{-1}\sum_g 2^g D_{g+r}^{(0,2^{-g})}(h;1),\qquad
V=2h-r.
$$
Here $D$ counts strict starts with the indicated offset and odd count, weighting each by $3^h2^{-g-r}$. Put $p=\log_3 2$, $\alpha=H_2(p)=0.9499555271\ldots$ (binary entropy).

**Theorem.** For any fixed $\delta>0$ and $G\ge 2^{(\alpha+\delta)r}$, uniformly over location, the normalized pooled law satisfies
$$\log E e^{tV}=r\log\cosh t+\log(\Psi(t)/\Psi(0))+O(e^{-c_\delta r})$$
on a fixed complex neighborhood of zero, with analytic $\Psi$ independent of the bank and $\Psi(0)>0$. In particular $EV$ converges to a constant, $EV^2=r+C+O(e^{-c'_\delta r})$, and $V/\sqrt r$ tends to a standard normal. The period can be as large as order $2^r$ on the retained support; using the formal unconstrained odd-count ceiling would cost order $3^r$.

## Exact finite comparison

The last $g$ departures are forced even. Going backwards from $2^g$ in the residual word, maintain $(C,h)$ starting at $(0,0)$, with updates $(2C,h)$ or $(2C+3^h,h+1)$. Then at step $j$ the label is $(2^{g+j}-C_j)/3^{h_j}$. Keep words with $0<C_r<2^r$. The running $C_j/2^j$ is nondecreasing, and at fixed $h_j$ its minimum is $(3^{h_j}-2^{h_j})/2^j$ by placing the ones last in reverse reading order. Hence $3^{h_j}<3\cdot2^j$. Each residual label exceeds $(2^g-1)/3>2^{(g+r)/16}$ under the stated cutoff. Thus all strict tests are automatic, and the final string of halvings itself is strict.

For each retained word $C_r$ is a unit modulo 3 since its last odd update adds $3^{h-1}$ and the first odd update gives one modulo 3, followed by doublings modulo 3. Integrality is the one class $2^{g+r}\equiv C_r\bmod 3^h$: the order of 2 is $2\cdot3^{h-1}$ by $v_3(4^{3^j}-1)=1+j$ (induct by cubing). Intermediate labels are integral by undoing the last step: in either case integer divisibility at the higher modulus implies $3^{h_{j-1}}\mid 2^{g+j-1}-C_{j-1}$. Each valid inverse automatically has the required parity.

Consequently for **any** test $f$ of the residual word, on extending $\mu$ to those words,
$$\left|\mu(f)-\tfrac32 E_{\rm fair}[f\,1_{0<C_r<2^r}]\right|
\le \frac1G\sum_{1\le h<pr+1}\binom rh\,3^h2^{-r}\sup_{|w|=h}|f(w)|,$$
where $|w|$ denotes the number of ones. Each progression misses its ideal count by less than one. The pure weight sum is $O(2^{\alpha r}/\sqrt r)$: consecutive terms counted backwards near and below $pr$ have ratio at most $p/(3(1-p))+o(1)<1$ and the top term obeys Stirling. This proves an exponential bound even for $f=e^{tV}$ on a sufficiently small fixed disk. One need not cover a complete period. The comparison is of **aggregated** mass, not the mean of individually normalized laws.

## Why the offset restriction only changes cumulants by constants

Under fair reverse bits let $U_r=C_r/2^r$. The event $U_r<1$ can be lost on step $r+1$ only if the next increment exceeds $2^{-d}$ or if $U_r$ is within $2^{-d}$ below 1, where $d=\lfloor r/100\rfloor$. The first probability is at most
$$2^{d/2}[(1+\sqrt3)/(2\sqrt2)]^r$$
by a half moment. For the second, fix all bits after position $d$ and group the first $d$ by odd count $a$. Then $U_r=2^{-d}(C_d+3^a U_{\rm rest})$. At fixed $a$ the $C_d$ are distinct: their last bit is recovered by parity of $C_d$ and then the update is invertible. Thus at most two per count lie in the width-$2^{-d}$ window. The total probability is at most $2(d+1)2^{-d}$. Both errors decrease exponentially. Requiring $U_r>0$ changes this by at most $2^{-r}$.

Now tilt by giving each one weight $e^t/(2\cosh t)$ and each zero weight $e^{-t}/(2\cosh t)$. The tilted mass of $0<U_r<1$ converges exponentially to an analytic $\Psi(t)$ on a small disk: differences between consecutive lengths use the above exponentially rare events with absolute likelihood ratio bounded by $(e^{|\Re t|}/|\cosh t|)^{r+1}$. At zero the limit is positive. The infinite sum of offset increments has finite half moment by the same geometric estimate, and prepending enough zero bits makes its remaining contribution less than one with positive probability. Combining with the finite comparison and shrinking the disk to keep the normalization nonzero proves the formula. Cauchy's estimate gives the moment corrections, and substitution $t=iu/\sqrt r$ gives the CLT.

**Finite check.** At each $r=1,\ldots,12$ enumerate the two recursions above, pruning $C_j\ge2^j$ and discarding $C_r=0$. For each word and each initial exponent $2,6,17,37$ the integral congruence had exactly one hit in a period and discrepancy below one in the next 17 consecutive exponents starting there (13,144 word/location checks). These checks concern the conductor only.

**Limit of this transfer.** The bank is still exponential, while the [moving peak test](https://github.com/eliottcassidy2000/math/commit/a55ad18d208b1c78ede492cbe67a64d230be9fde) needs a specified width with $r$ itself changing. The strictness shortcut above may also fail when $r$ is about $23g$. Neither a single-clock peak estimate nor Collatz convergence follows.
