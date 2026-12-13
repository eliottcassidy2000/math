# Prime gaps force a changing parity row inside the Gilbreath staircase

Let $q_0=3,q_1=5,\ldots$ be the odd primes, $g_i=(q_{i+1}-q_i)/2$, and $Dg_i=|g_{i+1}-g_i|$. Cell $(i,t)$ reads the apex on $[i,i+t]$. Orange means at least two in these units. Its top-attached staircase consists of the subintervals of $[i,i+t]$. The outer staircase in question asks that every orange cell have $i>t$. In particular $i=0$ is then safe at every depth, which gives Gilbreath's leading one.

## A theorem for actual primes

**PROVED using the cited prime distribution results.** Fix $0<\epsilon<5/12$. Write $L=\log N$ and $l=\log L$ with natural logarithms. In either row of this table, for all sufficiently large $N$, **every** block of $W$ consecutive half-gaps among the first $N$ has both an odd and an even entry on **each** difference row $0\le d\le B$ of its own triangle. Constants $c>0$ may depend on $\epsilon$. Round $W$ up and $B$ down.

| Block width $W$ | Depth $B$ |
|---|---|
| $N^{7/12+\epsilon}$ | $\exp(c L^{1/3}/l^{4/3})$ |
| $N\exp(-L^{3/4}/(2\sqrt l))$ | $\exp(c\sqrt L/l)$ |

In particular $B$ exceeds every fixed power of $\log N$ eventually. The first row supplies $\gg N^{5/12-\epsilon}$ witnesses with disjoint top supports at **each** such depth in any interval of length at least a fixed positive fraction of $N$. An edit of one top entry can affect at most one of these disjoint blocks. The same lower bound holds for the number of parity edits needed to make a specified one of these rows constant on that interval.

**Integer consequence.** Consider a cone of at least $W$ half-gaps. If its apex is orange, every row through $B$ must have an entry at least **three**. Indeed a cut with entries at most two has a literal one wherever it is odd. To attain the maximum two under further differences, all letters of that cut must be zero or two. This follows directly by induction. For an apex two its parents must be zero and two, the subword producing two uses only extremes, and a remaining endpoint one would stay one through every fold against an extreme. [Maximum rigidity and binary strips](GILBREATH-BOUNDARY-FRONT.md)

For a down-right violation $i\le t$, take $N=i+t+1$ so the cone contains at least half the first $N$ gaps. Proving that each sufficiently large such cone reaches a cut bounded by two by the second displayed depth would suffice for the eventual outer staircase. More locally, if some row $d\le B$ is bounded by three in a candidate violation, it must contain a consecutive run of at least $B-d+1$ entries all in $\{0,3\}$. Apply maximum rigidity to a three on row $B$. The theorem leaves the decay of integer heights open. An odd witness could itself still be orange.

## Two opposite discrepancies in every short interval

Set $\chi=\chi_4$, valued $1,-1,0$ on $1,3,$ and the even residue classes modulo four. We first prove the following local estimate. Let $x$ be large, $A=\log x$, $a=\log A$ and $h\le x/2$. Use either pair
$$
 h\ge x^{7/12+\epsilon/2},\quad R=(A/a)^{1/3},
 \qquad\text{or}\qquad
 h\ge x\exp(-A^{3/4}/\sqrt a),\quad R=\sqrt A .
$$
The primes in $(x-h,x]$ contain two contiguous subblocks, one whose sum of $\chi$ is at least $\exp(c_0R/a)$ and one whose sum is at most $-\exp(c_0R/a)$, for some $c_0>0$.

**Choice of modulus.** For a small constant $\eta>0$ put $z=\eta R$. Form $M$ from the primes $p\le z$ congruent to three modulo four, omitting at most one of them as specified below. Write $r=\omega(M)$ and $Q=4M$. By the fixed-modulus prime number theorem $\log Q\sim z/2$ and $r\sim z/(2\log z)$. Apply Landau–Page up to conductor $e^{2z}$ with height $2$. At most one primitive character can have a real zero above $1-b'/z$ for an absolute $b'>0$. If that conductor divides the prospective $Q$, remove one odd prime factor of it from $M$. Conductors dividing four are fixed and have no such zero for large $z$. Since $\log Q\asymp z$ after the omission, every potential exceptional real zero for the chosen $Q$ satisfies $\beta\le 1-c_2/\log Q$ with **absolute** $c_2>0$. [Page theorem in Drappeau–Fiorilli, Theorem 1.2](https://arxiv.org/pdf/2003.02201#page=2)

**Uniform weighted counts.** For each unit $b$ modulo $Q$ we therefore have
$$
 \sum_{x-h<p\le x,\ p\equiv b\bmod Q}\log p
   =\frac h{\varphi(Q)}\big(1+O_\epsilon(e^{-c_3 R})\big).
$$
Indeed $h/\varphi(Q)\ge x^{7/12+\epsilon/4}$ eventually in both ranges. In the short-interval prime number theorem of Thorner and Zaman take $\lambda=1$ and $\theta=7/12$ by Remark 1.3. The denominator of its error exponent is
$$
 \log Q+(\log(x/h))^{2/3}(\log^+\log(x/h))^{1/3}+A^{2/5}a^{1/5}.
$$
This is $O(A/R)$ in the respective ranges. The constants are uniform for $0<\eta\le1$ fixed and $x$ sufficiently large depending on $\eta$, since the zero exclusion constant $c_2$ can be chosen independently. Choose $\eta$ small enough that $M e^{-c_3R}=o(1)$. [Thorner–Zaman, Theorem 1.1 and Remark 1.3](https://arxiv.org/pdf/2108.10878#page=1)

**Why three modulo four.** On the first quarter of the residue interval, we have the exact identity
$$
 S=\sum_{1\le j\le M,\ (j,M)=1}\chi(j)
  =\sum_{d\mid M}\mu(d)\chi(d)\sum_{b\le M/d}\chi(b)
  =2^{r-1}.
$$
All products $\mu(d)\chi(d)$ equal one. The inner sum is one precisely for $M/d\equiv1\pmod4$ and zero otherwise. Exactly half the divisors qualify. On translating the segment by $2M$, coprimality is unchanged and the odd residues switch sign.

Sum the weighted counts against $\chi$ over residues $1,\ldots,M$ modulo $Q$, then over $2M+1,\ldots,3M$. All primes here exceed $Q$. The two sums are $(h/\varphi(Q))(\pm S+o(1))$. Each sum comes from at most $h/Q+2$ contiguous blocks of primes, one per period intersected, including clipped end blocks. Thus there are opposite weighted block sums each of magnitude $\gg S$. On any such block of length at most $M$ in integer coordinates, replacing every $\log p$ by the log of the block's first prime costs $O(M^2/x)=o(1)$. Hence the corresponding unweighted magnitudes are $\gg S/\log x\ge\exp(c_0R/a)$ after decreasing $c_0$. This proves the local estimate. Its two signs avoid any assumption about the mean of a candidate periodic word.

## From prime races to the triangular array

In a sign word of period $P$, any subblock breaks into full periods and a remainder of length less than $P$. At least one direction of discrepancy is therefore bounded in magnitude by $P$, according to the sign of a full period. The preceding result excludes **every** period smaller than $\exp(c_0R/a)$ for the word of prime signs on this interval.

To pass to indices, end a block of $W$ gaps at prime $x=q_{j+W}$ and take $h=W/3$. The primes in $(x-h,x]$ belong to the block, since consecutive odd primes are at least two apart. We have $2W\le x\ll N\log N$, so $A\asymp L$. In the first case $W/3\ge x^{7/12+\epsilon/2}$ eventually. In the second $A\sim L$ and the factor $1/2$ in the exponent of $W$ absorbs the logarithm from the upper bound on $x$. This gives the stated two ranges with room to decrease $c$.

The sign ratio $\chi(q_{i+1})/\chi(q_i)$ is $(-1)^{g_i}$. Hence a parity period $P$ in $g$ forces a period $2P$ of the sign word, since the product over two successive turns is one. Write $\Delta=1+E$ over $\mathbb F_2$, with $E$ a one-step forward shift. If row $d$ is constant modulo two on the cone, then $\Delta^{d+1}g=0$ there. Taking $P$ the least power of two at least $d+1$ gives $\Delta^P=1+E^P$ and therefore parity period $P$. We have $2P<4(d+1)$, too small by the local estimate once $c$ is chosen smaller. This proves the theorem with each window tested on its own input alone.

## More disjoint witnesses on every macroscopic cone

**PROVED.** For any fixed $0<\delta<1$ and $0<\epsilon<5/12$, every interval of at least $\delta N$ half-gaps among the first $N$ contains $\gg_{\delta,\epsilon}N^{5/6-\epsilon}$ disjoint subblocks on **each of which** the two-parity conclusion holds simultaneously for all $d$ up to the first table depth, decreasing $c$ if necessary. This improves the count of witnesses while retaining the earlier uniform width estimate. The extra witnesses can be unevenly spaced.

Use $X\le x\le2X$, $h=\alpha x$, $\alpha=X^{-5/6+\epsilon}$, $R=(\log X/\log\log X)^{1/3}$ and $T=X^{5/6-\epsilon/2}$. Use the same $Q$ constructed at $X$ in the proof above with a sufficiently small $\eta$. We claim the weighted progression estimate with relative error $O(e^{-c_4R})$ holds simultaneously for all reduced residues outside a set of $x$ of measure $o(X)$.

For one residue $b$, subtract the explicit formula at $x$ and $(1-\alpha)x$ **before** removing higher prime powers. The latter contribute $O((h/\sqrt X+1)\log^2 X)$ by counting possible bases separately for each exponent at least two. The truncation error is $O((X/T+1)\log^2 X)$. After normalization by $h/\varphi(Q)$ both errors are $O(X^{-\kappa})$ for some $\kappa>0$, since $Q=X^{o(1)}$. The explicit formula writes the remaining normalized error, up to sign, as
$$
 \sum_{\chi'\bmod Q}\overline{\chi'}(b)
     \sum_{\rho=\beta+i\gamma,\ |\gamma|\le T}
       x^{\rho-1}\,\frac{1-(1-\alpha)^\rho}{\alpha\rho},
$$
where nontrivial zeros are counted with multiplicity, including any real exceptional zero. The final factor is at most two in absolute value, by its integral representation. The correction terms independent of $x$ cancel on subtraction. [Thorner–Zaman, explicit formula immediately before (4.2)](https://arxiv.org/pdf/2108.10878#page=9)

By the Vinogradov–Korobov region and the previous removal of a possible exceptional conductor, all these zeros have $(1-\beta)\log X\ge c_5R$. For small fixed $\nu>0$,
$$
 (QT)^{12/5+\nu}\le X^{2-\kappa'}
$$
for some $\kappa'>0$, since $(5/6-\epsilon/2)\cdot12/5<2$. The density bound $N_Q(\sigma,T)\ll_\nu(QT)^{(12/5+\nu)(1-\sigma)}$ now gives
$$
 \sum_{\chi',\rho}X^{-2(1-\beta)}\ll e^{-c_6R}.
$$
Indeed the range $j\le(1-\beta)\log X<j+1$ contributes at most a constant times $e^{-2j+(2-\kappa')(j+1)}$, summed from $j\ge c_5R-1$. [Thorner–Zaman, Theorem 2.1 and (2.4)](https://arxiv.org/pdf/2108.10878#page=4)

For the mean square on $[X,2X]$ with measure $dx/X$, expansion and integration bound each cross term in absolute value by a constant times
$$
 X^{\beta-1}X^{\beta'-1}/(1+|\gamma-\gamma'|).
$$
A unit interval of ordinates contains $O(Q\log X)$ zeros over all characters by the standard Dirichlet zero count, also for induced characters since their extra Euler factors have no zeros in the open critical strip. The row sum of this last reciprocal kernel is thus $O(Q\log^2 X)$. By $2uv\le u^2+v^2$ the mean square is $O(Q\log^2 X\, e^{-c_6R})$. The constants $c_5,c_6$ may be chosen uniformly for fixed $\eta\le1$. Take $c_4<c_6/8$ and then $\eta$ small enough that $Q\le e^{c_4R/2}$. Chebyshev's inequality and a union over at most $Q$ residues prove the claim. [Dirichlet zero count, Bennett–Martin–O'Bryant–Rechnitzer, Theorem 1.1](https://personal.math.ubc.ca/~bennett/BeMaObRe-MathComp-2021.pdf#page=2)

At each good endpoint the two discrepancy blocks follow exactly as above, since $Me^{-c_4R}=o(1)$. In any fixed positive fraction of $[X,2X]$ we can pack $\gg1/\alpha$ disjoint good windows by successively removing endpoints within $2\alpha X$ of a selected endpoint. Finally a block of $\delta N$ consecutive half-gaps contains in its prime-value span an interval of length $\gg_\delta N\log N$ at heights comparable to $N\log N$, uniformly in its starting position by the prime number theorem at the two endpoints of its last half. A fixed positive fraction of some $[X,2X]$ of this scale lies inside that span. The packed windows give disjoint prime-index subblocks. Their parity periods are excluded by the same argument as before, giving the claim.

## Exact Collatz encoding and a model with a strict slope advantage

**PROVED.** In the halved Collatz map $T(z)=z/2$ for even $z$ and $(3z+1)/2$ for odd $z$, each binary word of length $k$ occurs for exactly one residue modulo $2^k$. Indeed equal first parities give a difference multiplied by an odd numerator and divided by two. Induction gives the equivalence of $k$ matching symbols and congruence modulo $2^k$. Thus the actual parity tape $g_i\bmod2$ specifies a unique two-adic $z$. For any index block above and $1\le P\le B$ we get
$$
 v_2(T^jz-T^{j+P}z)<W-P.
$$
Otherwise its half-gap word would have period $P$. In particular this one two-adic orbit has no eventual cycle of **any** period. The assignment retains precisely the parity data and discards the integer heights. The [usual Collatz reset calculation](GILBREATH-BOUNDARY-FRONT.md) uses a temporal drive instead of the spatial parity tape here.

A complementary theorem uses an ordinary **positive integer** $n$ and the **unhalved** map $U$, with odd step $3n+1$ and even step $n/2$. Take any nonnegative integer tape $b$ with $b_i\equiv U^i(n)\pmod2$. Suppose that in the cone $[i,i+t]$ some cut $0\le d\le\min(t,2^{20})$ is bounded by two. Let $P$ be the least power of two at least $\max(1,d)$ and put $\gamma=\log_2(3/2)$. If its apex is orange then
$$
 t<\gamma i+(1+\gamma)P+2\log_2(3(n+1)).
$$
Thus whenever such a cut is available uniformly, the asymptotic upper slope for orange depths is at most $0.585$, strictly smaller than the proposed diagonal slope one. This is a theorem about all lifts satisfying the cut hypothesis. It uses no convergence assertion for positive Collatz orbits.

In fact the cut must be entirely even by maximum rigidity. Hence the initial parity segment has period $P$. For $t\ge P$, the two states at indices $i,i+P$ agree in their next $t+1-P$ parity symbols. There are at least $\lfloor(t+1-P)/2\rfloor$ even steps here since odd steps never occur adjacently. The initial difference of the two states is divisible by two to that power, by following their common branches. They are distinct by the finite cycle exclusion below. On the other hand $U^k(n)+1\le3(n+1)(3/2)^{k/2}$, by grouping each odd step with its following even step and allowing an unmatched final odd step. Comparing the lower and upper bounds on the difference gives the claim, which also holds for $t<P$.

**FINITE-EXACT cycle exclusion.** A positive return of period dividing $K=2^{20}$ would give a closed walk of length $K$. Write $s$ for its number of odd steps and $m$ for its least state. Multiplying all step ratios gives
$$
 2^{K-s}=\prod_{u\text{ odd step}}(3+1/u)\le (3+1/m)^s,\qquad 6^s<2^K.
$$
The largest possible $s$ is $s_*=405644$ by integer powers. Bernoulli's inequality gives $3^s/2^{K-s}\ge(1-1/(3m+1))^s\ge1-s/(3m)$. Thus
$$
 m\le \frac{s_* 2^{K-s_*}}{3(2^{K-s_*}-3^{s_*})}<211486.
$$
The checker verifies descent below the starting value for every integer from two through 211485. The sole remaining cycle through one has period three, which does not divide $K$. The difference between the two Collatz conventions matters here. For the halved cycle starting at one, the lift $1,4,1,2,1,2,\ldots$ has a cut at depth two equal to $0,2,0,0,\ldots$. The first site then alternates between zero and two forever.

**Replay.** Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_staircase_collatz.py`. It verifies the two finite bounds in the cycle argument, the divisor-sign calculation on small moduli, and the parity and periodicity implications on finite words. The analytic estimates are applications of the cited results.
