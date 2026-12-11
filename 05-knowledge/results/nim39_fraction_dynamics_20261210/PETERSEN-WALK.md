# Mixing by randomly translating one losing Nim move

Start at the empty configuration on the binary norm circle of order $N=q+1$, $q=2^m$. At the ticks of a rate-one Poisson clock, choose a site uniformly and XOR a translate of a fixed word into the configuration. The local pentads in the [encoder table](PENTAD-AUTOMATA.md) give five-site moves, each supported on a Petersen piece. At every other rung one may use the centered minimal-polynomial move or any cyclic rule with the same kernel. Write $A$ for the rule, $C$ for its image and $K$ for its input kernel. The stationary law on $C$ is uniform. A comparison at fixed times counts Poisson ticks, so both parities of the number of moves are present. Exactly one pentad at every integer time would instead fix the parity of the resulting configuration.

**PROVED.** Put $M=|K|=q^2$, $b=\sqrt{2\log M}$ and let $d(t)$ be total variation distance to stationarity. As $m\to\infty$ the walk has the profile
$$
 t_*={N\over4}\log{N\over 2\log M},\qquad
 d\left(t_*+s{N\over 2b}\right)\longrightarrow\Phi(-s)
 \quad(s\in\mathbb R).
$$
Here $\Phi$ is the standard normal distribution function and all logarithms are natural. Hiding the $2m$ initial bits advances the center by $(N/4)\log(2\log M)$ relative to the center $(N/4)\log N$ for observing all $N$ physical switch parities. It also narrows the window from order $N$ to order $N/\sqrt{\log N}$. There is no need for a conjecture asserting five-tap rules on infinitely many rungs. The limit applies to the minimal-polynomial moves on every rung and to every infinite subsequence admitting a chosen sparse encoder.

There is an operational second meaning to the same profile. Choose one of the $M$ kernel words uniformly as hidden initial condition, run the independent switch clocks, and observe the **whole** resulting bit string. The optimal probability of recovering the hidden kernel word tends to $\Phi(-s)$ at the same time. Recovering this hidden word gives all $2m$ boundary bits. On the first composite Fermat circle these bits can encode an arbitrary $8\times8$ binary board in a prescribed cyclic order. Erasing the initial condition before observing the switches gives the mixture that controls mixing of the losing positions.

## Nearly orthogonal binary phases

Split the Poisson process into independent processes of rate $1/N$. At time $t$ each switch parity in sign coordinates is independently $+1$ with mean sign $\rho=e^{-2t/N}$, that is, probability $(1+\rho)/2$. The pushforward under $A$ has the same variation distance to uniform on $C$ as the unprojected product law convolved with the uniform measure on $K$ has to uniform on all words. Indeed both lifted laws are constant on each coset; each coset has exactly $M$ words.

The sign vectors in $K$ have entries $v_a(j)=(-1)^{\mathrm{Tr}_{q^2/2}(a\zeta^j)}$, $a\in\mathbb F_{q^2}$. They span all homogeneous recurrence solutions since the trace pairing is nondegenerate and the powers of $\zeta$ span the field. Distinct phases obey
$$
       |\langle v_a,v_{a'}\rangle|\le 2\sqrt q.
$$
Indeed the product is the trace character on the nonzero norm fiber of $a+a'$. Its sum is a binary Kloosterman sum up to sign, bounded by Hasse on the associated elliptic curve. This is the dual Zetterberg weight estimate. [Norm-fiber proof](NORM-INSERTIONS.md) · [Schoof–van der Vlugt, theorem 5.1 and its proof](https://reneschoof.github.io/vdvhecke.pdf#page=16)

The rest of the proof works for any growing family of $M$ distinct sign vectors with $\log^2 M=o(N)$ and maximum *normalized* off-diagonal inner product in absolute value $o(1/\log M)$. The family need only be a group for the statement about a quotient walk. Write $U$ for independent fair signs $x_j$. At planted phase $v$ their means are $\rho v_j$. The likelihood and its standardized correlation are
$$
 S_v=N^{-1/2}\langle v,x\rangle,\qquad
 L_v=\exp(\theta\sqrt N S_v-N\log\cosh\theta),\qquad \theta=\operatorname{arctanh}\rho.
$$
The mixture likelihood is $L=M^{-1}\sum_v L_v$. Set $a=\sqrt N\rho=b+u+o(1)$ with $u$ fixed. For the times in the statement $u=-s$. Choose $\delta=b^{-1/2}$, so $\delta\to0$ and $b\delta\to\infty$. Under its own phase, $S_v-a$ tends to a standard normal by the bounded-summand central limit theorem. Under $U$, Hoeffding and a union bound give $\Pr(\max S_v>b+\delta)=o(1)$. Under the mixture the same event has probability at least $\Phi(u)+o(1)$. This lower-bounds variation distance.

For the upper bound truncate $L_v$ to $Y_v=L_v\mathbf1_{S_v\le b-\delta}$. Each mean under $U$ tends to $c=\Phi(-u)$. On its retained set
$$
 {L_v\over M}\le \exp\{-b\delta+O(1)+o(1)\}.
$$
This follows by expanding $\theta$ and $\log\cosh\theta$, using $a^4/N=o(1)$. Thus the diagonal terms in the second moment of the averaged $Y_v$ are $o(1)$. For $v\ne w$, independence under $U$ gives
$$
 E_U[L_v L_w]=\prod_j(1+\rho^2 v_jw_j)=1+o(1)
$$
uniformly, by the overlap hypothesis and $N\rho^4=o(1)$. Under the law tilted by $L_v L_w$, different coordinates are still independent. The mean of $x_j$ is $\rho(v_j+w_j)/(1+\rho^2 v_jw_j)$. Both $S_v$ and $S_w$ have mean $a+o(1)$, variance $1+o(1)$ and covariance $o(1)$. The bivariate bounded-summand central limit theorem, applied along any sequence of distinct pairs, shows that both truncation events occur with probability $c^2+o(1)$ uniformly. Hence $M^{-1}\sum Y_v\to c$ in $L^2(U)$. The discarded likelihood has mean $1-c+o(1)$. Since variation distance is $E_U(1-L)_+$, truncation bounds it above by $1-c+o(1)$, proving the profile.

For hidden-word recovery choose the largest $S_v$, breaking ties arbitrarily. Under phase $v$, the means of its competitors are at most $a\max_{w\ne v}|\langle v,w\rangle|/N=o(1/b)$. Hoeffding and the union bound place every competitor below $b+\delta$ with probability tending to one; the correct correlation exceeds that threshold with probability tending to $\Phi(u)$. For the converse, every decoder partitions observation space into $M$ decisions. Its success from the event $S_v\le b-\delta$ is at most $\sup_{v,S_v\le b-\delta} L_v/M=o(1)$ after summing the disjoint decisions. The complementary event has planted probability $\Phi(u)+o(1)$. This also proves the optimality statement for randomized decisions by conditioning on their independent random seed.

## What the second moment sees

**PROVED.** At $N e^{-4t/N}=\log M+z$ for fixed $z$, the chi-square divergence from stationarity tends to $e^z$. The diagonal products in $E_U L^2$ contribute $(1+\rho^2)^N/M\to e^z$ and all off-diagonal products average to $1+o(1)$. More generally they remain $1+o(1)$ throughout $N\rho^2=O(\log M)$. In particular the variation-distance center occurs at $N\rho^2=2\log M$ while the second-moment center occurs at $\log M$. At the former, chi-square divergence is of order $M$. The time between the two centers is $(N/4)\log 2$, many variation-distance windows. The high likelihoods near an individual kernel word account for this separation. A Gram or tensor second moment without the truncation above would miss the actual testing threshold.

## Reading the 39 chessboard parities before observing the noise

The first $2m$ consecutive switch bits identify the hidden initial word, so a measurement on that boundary fixes a subset of possible phases. Conditional on its reading, the phase is uniform on the fiber. Every overlap bound in the proof is inherited by each subset. Consequently, whenever the remaining fiber size $B$ tends to infinity, one replaces $M$ by $B$ throughout the testing and recovery profile, uniformly among fibers of the same size. Here the testing experiment compares extra noisy measurements of this conditional phase to fair signs. This holds for nonlinear measurements with nonuniform fiber sizes, by conditioning on the particular reading; averaging uses the actual distribution of readings.

On the first composite circle, write the 64 consecutive bits onto an $8\times8$ board in row-major order. Reading every rank, file and the two ordinary families of diagonal parities gives rank 39 and leaves **exactly $B=2^{25}$ phases** for every reading. The unobserved phases form the translated 25-dimensional space of chess-line ghosts. The noisy observation is still a string on all $N=2^{32}+1$ sites. This gives an exact finite use for the 39 decomposition in a stochastic Nim automaton. [Rank over the binary field](../chess_four_line_rank39_knight_probes_20261204/README.md)

There is a sharp adversarial guarantee before observing any chess lines. At even $m\ge4$ the dual weight formula realizes every $w=(q+1-t)/2$ with $t^2<4q$ and $t\equiv1\bmod4$. Its largest $t$ is $2\sqrt q-3$. Thus the 64-bit boundary word at the first composite can be recovered uniquely from the full physical switch string after **any 1,073,709,056 bit corruptions**. One more corruption can make two boundary words indistinguishable: the minimum distance $q/2-\sqrt q+2=2,147,418,114$ is even and a midpoint of a closest pair is at half this distance from each. Revealing the parity line readings retains the guarantee; its restricted worst-case optimum requires the distance of that particular subcode. [Dual weight formula, theorem 5.1](https://reneschoof.github.io/vdvhecke.pdf#page=16)

There are also finite success bounds, so a limit theorem need not be substituted at this single ring. Write $\eta=2\sqrt q/N$, $a=\rho\sqrt N$, and let $P_*$ be optimal recovery after the scan. At any $a\eta<h<a$,
$$
 P_*\ge 1-e^{-(a-h)^2/2}-(B-1)e^{-(h-a\eta)^2/2}.
$$
For every real $h$,
$$
 P_*\le
 \Pr\{(2Y-N)/\sqrt N>h\}+e^{\theta\sqrt N h-N\log\cosh\theta}/B,
 \qquad Y\sim\mathrm{Bin}(N,(1+\rho)/2).
$$
The lower bound applies Hoeffding separately to the true correlation and all competitors. The upper bound splits the disjoint decision regions as in the profile proof. The binomial is the exact law of the true correlation for every one of the $2^{25}$ compatible boundary boards. Replacing the parity line readings by integer line sums can change the fiber sizes.

## Entropy of the unseen phase and higher tensor moments

**PROVED.** Keep $a=b+u+o(1)$ and let $V$ be the uniform hidden phase, $X$ the noisy full switch record, $P$ the resulting mixture, and $U$ fair signs. In natural entropy units,
$$
 {D(P\Vert U)\over b}\longrightarrow \phi(u)+u\Phi(u),\qquad
 {H(V\mid X)\over b}\longrightarrow \phi(u)-u\Phi(-u),
$$
where $\phi$ is the standard normal density. At the transition center half the phase words are recoverable optimally in the limiting experiment, and the remaining conditional entropy is asymptotic to $b/\sqrt{2\pi}$. Both limits continue to hold after conditioning on a boundary scan with a growing fiber, using its size in $b$.

Under the planted experiment let $T=\log(L_V/M)$ and $R=M^{-1}\sum_{w\ne V} L_w$. Since $E_{P_v}L_w=1+o(1)$ for $w\ne v$, $E_P R$ in this joint experiment is bounded. Also $E_P(\log L)_-=E_U[L(\log L)_-]\le1/e$. The elementary inequalities
$$
        T_+\le (\log L)_+\le T_++\log(1+R)
$$
therefore give $E|\log L-T_+|=O(1)$ uniformly in this window. Taylor expansion and the planted binomial law give $T/b\Rightarrow u+Z$, $Z\sim N(0,1)$, with bounded second moments. Finally the posterior surprise of the correct phase is $\log L-T$. The respective normalized observables converge jointly in distribution to $((u+Z)_+,(-u-Z)_+)$ and their means converge. For $a/b\to c\in(0,\infty)$, the same proof after division by $\log M$ gives $D(P\Vert U)/\log M\to(c^2-1)_+$ and $H(V\mid X)/\log M\to(1-c^2)_+$.

There is a distinct transition for every fixed integer tensor order $k\ge2$. At $a^2=(2/k)\log M+z$ with $z$ fixed,
$$
                       E_U L^k\longrightarrow 1+\exp\!\left({k\choose2}z\right).
$$
To see this, expand into ordered $k$-tuples of phases. For one tuple $v_1,\ldots,v_k$, independence of bits and expansion over even powers at each site give
$$
 E_U\prod_{i=1}^k L_{v_i}
   =\exp\!\left(\rho^2\sum_{i<j}\langle v_i,v_j\rangle
                         +O_k(N\rho^4)\right).
$$
All distinct-phase cross terms are $o(1)$ in the exponent. A tuple with blocks of equal phases of sizes $s_1,\ldots,s_j$ therefore contributes a factor asymptotic to $\exp(a^2\sum_i\binom{s_i}2)$. Including the number of choices of distinct phases and dividing by $M^k$, the power of $M$ is $\sum_i(s_i-1)(s_i/k-1)$. It vanishes only for all singletons or one block of size $k$. These two possibilities give precisely the two terms in the limit. This gives a full hierarchy of tensor thresholds for the same hidden-phase experiment. The variation-distance and Shannon profiles above describe the operational cost at the signal level where individual phases become identifiable as information grows.
