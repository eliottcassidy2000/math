# The physical harmonic endpoint law up to a near-critical reciprocal cutoff

This is a deduction using [Plasma T1(iii)](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L634-L656), with the replacement scheme of the [post-horizon cutoff](https://github.com/eliottcassidy2000/math/commit/9e77f8fe20802a456880ad96e0c26ceb955b9f12). It tests a singular signed observable, not convergence of any single orbit.

For $x$ uniform on $1,\ldots,2^s$ use shortcut Collatz $T$, odd count $K_j$, endpoint $a=T^s x$, $q=3^{K_s}$ and $Y=a/q$. Put $U=x/2^s$, and $W$ the next $r$ parity bits starting at $a$. The affine offset gives $Y\ge U$. In fact $a\le q$ **exactly**: the same parity word on $x-2^s$ gives $a-q=T^s(x-2^s)\le0$, since nonpositive integers stay nonpositive. Thus no choice of wrapped representative is needed.

Let $\theta=\log_2 3$, $\rho=\theta/2$, $\lambda=1-\rho$, $g=\sqrt s\log_2 s$. Uniformly for
$$
1\le L\le2^{\rho s-g},\qquad 0\le r\le g/8,
$$
give each start weight $w_L(Y)$, where either

* $w_L(y)=\min(L,1/y)$, with $I_L=1+\ln L$; or
* $w_L(y)=\mathbf1_{y\ge1/L}/y$, with $I_L=\ln L$.

For every $A>0$ the **unnormalized** weighted law satisfies
$$
\left\|\mathbb E[w_L(Y)\,\delta_{(K_s,W)}]-I_L\,(\mathrm{Bin}(s,1/2)\otimes\mathrm{Unif}_r)\right\|_1
=O_A(s^{-A}).
$$
In particular, at $r=1$ the signed expectation against $\mathbf1_{a\ {\rm odd}}-1/2$ tends to zero faster than any inverse power, even without dividing by the harmonic mass.

## Uniform transport on the pieces

On any interval of $M\ge 2^{\lambda s+g/2}$ consecutive positive starts, for every $j\le s$ the law of the count at $j$ and the following $r$ bits is within $O_A(s^{-A})$ of the corresponding binomial times fair law. For $j\le d=\lceil s^{1/4}\rceil$ this follows by complete parity blocks. Otherwise telescope artificial fair prefixes up to length $j-d$. At each step keep the consecutive even image or fill the odd image of spacing three to its full interval. At artificial prefix length $i$ with $J_i$ ones the ideal length is $M2^{-i}3^{J_i}$. Except with superpolynomially small probability, simultaneously $|\theta(J_i-i/2)|\le g/8$ by fair concentration. The ideal log length is then at least $3g/8$, and $O(1)$ rounding per step leaves the relative error $O(s2^{-3g/8})$ by induction.

Each replacement costs an exponentially small (in $g$) parity imbalance and $O_B(d^{-B})$ for filling the odd class: use T1(iii) on the child interval for the joint endpoint and count after $d$ steps and then continue deterministically. Discard exceptional prefixes in each comparison. At the final artificial prefix the remaining $d+r$ real letters are fair up to $O(2^{d+r-3g/8})$ by the parity bijection. Summation with sufficiently large $B$ proves the claim.

Consequently on every such interval, except on mass $O_A(s^{-A})$, $|\theta(K_i-i/2)|\le g/8$ simultaneously for $i\le s$. Here only the one-time marginals and a union bound are used. The exact normalized offset then gives
$$
0\le Y-U=\sum_{i=1}^s \frac{2^{i-1-s}\mathbf1_{T^{i-1}x\ {\rm odd}}}{3^{K_i}}
\ll 2^{-\rho s+g/8},
$$
by summing a geometric series with ratio $2^\lambda>1$.

## Pay for oscillation before multiplying by the cutoff

Partition $U$ into shells $(2^{-j-1},2^{-j}]$, $0\le j<J=\lfloor\rho s-3g/4\rfloor$. The discarded bottom has weighted mass at most $L2^{-J}\le2^{1-g/4}$, also for continuous uniform measure. Subdivide each shell into $2^b$ equal right-closed cells with $b=\lceil (A+4)\log_2 s\rceil$. All have at least $2^{s-J-b}\ge2^{\lambda s+g/2}$ starts for large $s$ and their exact sampling probabilities equal their lengths.

On a shell the weight is always at most $2^{j+1}$ since $Y\ge U$. This cancels the scale of the shell probability. Off the exceptional set, replacing $Y$ by a fixed cell point costs $O(2^j(2^{-b}+2^{-5g/8}))$ by the reciprocal derivative bound. For the hard cutoff discard cells meeting the threshold or within the offset bound of it: at most a constant number per shell, costing $O(2^{-b})$ per shell in either measure. Apply the interval law to the constant weight in each remaining cell. Summed over cells, both the exceptional mass and transport errors cost $O_{A'}(s^{-A'})$ per shell for arbitrarily large $A'$. Continuous quadrature costs the same oscillation allowance. Summing over $O(s)$ shells proves the formula since $\int_0^1w_L=I_L$.

## Why there is no contradiction with the inverse-two cycle

On uniform units $1\le u\le Q=3^k$, $k>0$, the **uncut** signed reciprocal mean is
$$
\frac Q{2\varphi(Q)}\sum_{3\nmid u,\ 1\le u\le Q}(-1)^{u+1}/u
\longrightarrow \tfrac12\ln2.
$$
But an upper cap or hard truncation at $L=o(Q)$ makes this signed mean $O(L/Q)$: use the alternating-sum bound on the whole range and on the removed multiples of three (for the hard cutoff start each sum at its first retained term). Thus even the virtual law loses its bias before the very smallest sites are resolved. On the physical experiment, $q$ changes with the path. Taking $L$ all the way to the actual $q$ is **not** justified by this argument.
