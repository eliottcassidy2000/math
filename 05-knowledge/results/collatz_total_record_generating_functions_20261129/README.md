# Total Collatz records: inverse generating functions and a 3-adic pruning rule

This changes the statistic in the [Collatz-27 first-descent work](../collatz27_moore27_thresholds_20261129/README.md) and its [bounded-glide extension](../collatz27_interacting_glide_blocks_20261129/README.md). Use ordinary Collatz steps: $n/2$ for even $n$ and $3n+1$ for odd $n$. Let $\tau(n)$ count steps to **first** hit 1, including $\tau(1)=0$. Write $\tau(n)=\infty$ if it never hits. A finite strict record $n$ satisfies $\tau(m)<\tau(n)$ for all $1\le m<n$. No global termination assumption is used; if there is a first nonterminating start, the finite strict record list ends before it. The first-descent time can be much shorter: for 27 the ordinary times are 96 to first fall below 27 and 111 to reach 1.

## Inverse series with the root cycle removed

Let $P_t(z)=\sum_{\tau(n)=t}z^n$. Define the arithmetic section operator $\mathcal R(z^y)=z^{(y-1)/3}$ if $y\equiv4\bmod6$ and $y\ne4$, and zero otherwise. This excludes the spurious odd predecessor 1 of 4, which would reenter the root after three moves. Then
$$
P_0(z)=z,\qquad P_{t+1}(z)=P_t(z^2)+\mathcal R P_t(z).
$$
Indeed the ordinary predecessors of $y$ are $2y$ and, exactly on that section, $(y-1)/3$. No positive start is repeated across finite first-hit layers. Consequently the bivariate series $F(z,u)=\sum_{t\ge0}u^tP_t(z)$ satisfies
$$
F(z,u)=z+uF(z^2,u)+u\mathcal R F(z,u).
$$
The operator acts only on the exponent of $z$. For an odd-only recurrence, inverse moves from odd $y$ have $x=(2^k y-1)/3>1$ at cost $k+1$, taking all $k\ge1$ for which $2^k y\equiv1\bmod3$. This means even $k$ when $y\equiv1$, odd $k$ when $y\equiv2$, and no moves when $y\equiv0$; at $y=1,k=2$ exclude the root. The all-start series is recovered from the odd-start series by $F(z,u)=\sum_{j\ge0}u^j F_{\rm odd}(z^{2^j},u)$.

**Extract records from the complement, not from the minimum of one layer.** Put
$$
r_K=\operatorname{val}_z\left(\frac{z}{1-z}-\sum_{0\le t<K}P_t(z)\right)
=\min\{n:\tau(n)\ge K\}.
$$
The valuation is always defined, since $2^K$ has time $K$. The finite record pairs are precisely $(r_K,K)$ for which $r_{K+1}>r_K$. To see this, all smaller starts have time below $K$, and leaving the threshold set at $K+1$ means $\tau(r_K)=K$. The step plot $r_K$ is thus the inverse of the running maximum (with $\infty$ allowed). If a first nonhitting start exists, $r_K$ eventually stabilizes there; otherwise $r_K$ tends to infinity. The inverse recurrence may grow quickly, so this is not an assertion of efficient computation.

## Exact record pruning by a shorter competing trajectory

**First branches.**
1. An even record is exactly twice its immediately preceding record, as a necessary condition. If $2m$ is a record, $m$ must be one, since doubling a smaller competitor preserves comparison. No record can lie strictly between $m$ and $2m$: its time would already be at least $\tau(m)+1=\tau(2m)$.
2. A record greater than 2 cannot be $2\bmod3$. If $n\equiv2\bmod3$ and $n>2$, then $(2n-1)/3<n$ is an odd positive competitor with time $\tau(n)+2$.
3. If a record $n>1$ is $1\bmod3$, its next record is at most $(4n-1)/3<4n/3$, since that odd candidate has time $\tau(n)+3$. In particular doubling that class never gives the next record. Combined with the first two tests, every even record greater than 2 is divisible by 6.
4. No odd record is $5\bmod8$. For $n=4m+1$ with $m$ odd and $m>1$, the identity $3(4m+1)+1=4(3m+1)$ gives $\tau(4m+1)=\tau(4m)=\tau(m)+2$. The exception $m=1$ gives 5, which loses to 3. Combining the modulo-3 and modulo-8 conditions, the only odd record residues greater than 2 are $1,3,7,9,15,19\bmod24$. These are necessary, not sufficient.

**The same splice works deeper in the orbit.** Suppose a record start $N$ reaches an odd value $x$ after $r$ odd steps and $s$ halvings. Let $3x+1=2^k y$, $y$ odd, so $y$ is not divisible by 3. Put $h=2\cdot3^r$. If $y>1$ and $k>h$, define the shorter odd leg $x'=(2^{k-h}y-1)/3>1$. If $y=1$, the same construction works when $k>h+2$ (then $k-h$ is even and at least 4). The order/LTE identity $v_3(2^h-1)=r+1$ gives $x'\equiv x\bmod3^r$. Both are odd, so the difference is also even. Reverse the same original prefix, replacing its endpoint by $x'$. Each inverse odd step divides the difference by 3, each inverse even step doubles it, and the preserved even difference ensures the same parity throughout. These are positive integer inverse steps; the path cannot hit 1 prematurely since its odd endpoint is greater than 1.

Writing the original prefix as $2^s x=3^r N+C$ with $C\ge0$, the new start is $N'=(2^s x'-C)/3^r$. It has time $\tau(N)-h$. Prefixing it by $h$ even steps gives a competitor $2^h N'$ with exactly the original time. Yet
$$
3^r(2^hN'-N)
=2^s(2^h x'-x)-(2^h-1)C
=-(2^h-1)(2^s/3+C)<0 .
$$
This contradicts a strict record. Therefore a record's leg at odd position $r+1$ must have $k\le 2\cdot3^r$, except for a final leg to 1 where $k\le2\cdot3^r+2$. In particular the first odd leg of an odd record has at most two halvings (the final-leg exception could only contribute 5, already ruled out), and the second nonterminal odd leg has at most six. The splice is a certificate of domination, not a sufficiency test for records.

## Finite check

The replay certifies all strict records through $10^6$ by exact forward steps with caching, checks the 3-adic pruning on those record words, and replays inverse layers through depth 28 against the threshold valuation. There are 44 records through the limit. In particular:
$$
25:23,\quad27:111,\quad54:112,\quad73:115,\quad97:118,\qquad
837799:524 .
$$
The colon separates start and total time. This reproduces the finite record sequence in the range; it does not certify the location of any later record. For comparison see [OEIS total-time records A006877](https://oeis.org/A006877) and its [decimal-range companion A284668](https://oeis.org/A284668).

Replay: `node replay.js`.
