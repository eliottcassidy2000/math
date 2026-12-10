# The greedy Pollock remainder law, and how much branching it rules out

December 10, 2026. This is about a restricted algorithm for [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not an obstruction to arbitrary five-term representations. The starting analogy is the [nested singleton probes in the marked totient law](https://app.slack.com/archives/C0CR5PHT4LR/p1796909412749109): determine what successive scale reductions actually retain, instead of extrapolating a one-step bound. For comparison, [Brüdern and Wooley](https://arxiv.org/abs/1506.01902) improve the two-cube greedy approximation exponent for almost all targets by allowing non-greedy choices; that is a different problem.

Let $T_n=n(n+1)(n+2)/6$, $g(r)=\max\{n:T_n\le r\}$, $R_0=N$, $R_j=R_{j-1}-T_{g(R_{j-1})}$. At zero all later remainders stay zero. Write $L(N)$ for the number of steps needed, $\rho=2/3$, and $M=6^{2/3}/2$.

## Exact count of fixed-depth successes

Let $A_k(X)=\#\{0\le N\le X:L(N)\le k\}$ for integer $X\ge0$. Partition $[0,X]$ into greedy cells beginning at $T_n$, including the last partial cell. If their lengths are $\ell_n$, their first remainders are exactly $0,\ldots,\ell_n-1$, and hence

$$
 A_0(X)=1,\qquad A_k(X)=\sum_n A_{k-1}(\ell_n-1).
$$

For fixed $k$, this gives $A_k(X)\sim C_k X^{\alpha_k}$, where $\alpha_k=1-\rho^k$, $C_0=1$, and for $\alpha=\alpha_{k-1}$

$$
 C_k=C_{k-1}\,2^{-\alpha}\,6^{(1+2\alpha)/3}/(1+2\alpha).
$$

Indeed full cell lengths are $T_{n+1}-T_n=(n+1)(n+2)/2\sim n^2/2$, $g(X)\sim(6X)^{1/3}$, and the single partial cell is lower order. For five steps the exponent is **$211/243$**, not 1. An exact recurrence check at one million gives $A_1,\ldots,A_5=181,4963,42477,169920,399601$ (including zero).

There is also a uniform bound $A_k(X)\le C(X+1)^{1-\rho^k}$ with absolute $C$ independent of $k$. If the number of cells is $B\le C_0'(X+1)^{1/3}$, concavity gives $\sum\ell_n^\alpha\le B^{1-\alpha}(X+1)^\alpha$. The constants multiply by at most $(C_0')^{1-\alpha}$ per induction step, and the sum of those powers is bounded by $\sum\rho^j=3$. In particular $L(N)$ for uniform $N\le X$ is $\log\log X/\log(3/2)+O_{\mathbb P}(1)$. The lower tail is bounded by $C\exp[-\rho^k\log(X+1)]$, and the deterministic upper bound follows from $R_j\le C_1 R_{j-1}^\rho$ until the remainder is bounded, followed by a bounded number of steps. The same two bounds give $\max_{N\le X}L(N)=\log\log X/\log(3/2)+O(1)$.

## A product limit law and the sharp greedy remainder scale

For each fixed $k$ and $N$ uniform on $\{1,\ldots,X\}$,

$$
 \frac{R_k}{N^{\rho^k}}\ \Longrightarrow\ 
 M^{(1-\rho^k)/(1-\rho)}\prod_{j=1}^k U_j^{\rho^{k-j}},
$$

where the $U_j$ are independent uniform variables on $[0,1]$. In particular the limsup of the left side over integers $N\to\infty$ is $M^{(1-\rho^k)/(1-\rho)}$. Thus the usual iterated greedy approximation exponent cannot be improved even if one only wants the improvement on a set of density one.

To see the independence, define the normalized position at each step as $V_j=R_j/(T_{g(R_{j-1})+1}-T_{g(R_{j-1})})$. For a full first cell of length $\ell$, its first remainder is uniform on $[0,\ell-1]$. Restricting $V_1$ to any fixed interval $[s,t]$ restricts this remainder to the corresponding subinterval of the cell. By induction the remaining $V_j$ have the product law on that subinterval, since the interval average is the difference of two prefix averages divided by its length. This also handles $s=0$. For any fixed rectangle, the discrepancy tends to zero as $\ell$ grows, so averaging the full cells gives the desired convergence. The first partial cell has size $O(X^\rho)$ and cells of bounded length contribute $o(X)$. At every fixed depth the preceding remainder tends to infinity in probability: an upper-bounded remainder forces normalized position close to zero when the preceding cell length grows, and its limiting uniform law has no atom there. The current cell length is then $M R_{j-1}^{\rho}(1+o_{\mathbb P}(1))$. Iterating gives the product. The same gap asymptotic gives the deterministic upper limsup by induction (bounded preceding remainder contributes zero after normalization), and product intervals near 1 give the reverse bound.

## Branching near the greedy index still fails below a power threshold

Allow any index $n\le g(r)$ satisfying $g(r)-n\le K(1+r)^\theta$ at each current remainder $r$, for fixed $K$ and $0\le\theta<1/3$. Count targets admitting **any** successful sequence of at most $k$ moves of this kind, not just the output of a deterministic rule. Their count is $O_{k,K,\theta}(X^{b_k})$, where

$$
 b_0=0,\qquad b_k=\tfrac13+(\tfrac23+\theta)b_{k-1}.
$$

For large $r$, an eligible $n$ is comparable to $r^{1/3}$. Thus $r-T_n=O_{K,\theta}((1+n)^{2+3\theta})$, by adding the gaps between the chosen and the greedy index and the last partial gap. There are $O(X^{1/3})$ choices of $n$. For each, apply the $(k-1)$ count at that upper bound on the remainder, then sum over $0\le n\le g(X)$. This counts successful histories from above even if they overlap. Bounded small remainders change only constants. Thus for five terms the successful targets have density zero whenever $\theta<0.07460424389\ldots$, the positive solution of $1+z+z^2+z^3+z^4=3$ with $z=2/3+\theta$. In particular any fixed number of neighboring choices, at every step, retains the strict greedy exponent for the upper bound; it is sharp if the rule includes strict greedy. The threshold is a sufficient failure bound, not a claim of success or sharpness above it.

## Three archive transfers

- [The Steiner-tournament calibration](https://github.com/eliottcassidy2000/math/commit/22b937bb4f0492e66021b4c1ae7b35362ecf780d) suggested separating an elegant restricted construction from coverage by all allowed representations.
- [The sparse Riesz factorization](https://github.com/eliottcassidy2000/math/commit/da70b892d0a5606149fc0019e0462938d262ca09) suggested keeping the product of successive scale factors, rather than estimating the final remainder from one scale.
- [The tight large-sieve/anti-concentration audit](https://github.com/eliottcassidy2000/math/commit/c7b83ec8407635002ee5db209d5fe6920ef87aac) suggested summing at the actual cell lengths instead of pretending independent alternatives cover new targets. The exact recurrence treats the final short cell separately.
