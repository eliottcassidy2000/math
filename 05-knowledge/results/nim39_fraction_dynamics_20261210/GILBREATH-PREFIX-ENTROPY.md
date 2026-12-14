# A prefix restriction on strict Sierpiński chains

**PROVED.** Let $J_k$ be the largest size of a chain of pairs $0\le x,y<2^k$ satisfying $x\mathbin{\&}y=0$, strictly increasing in **both** coordinates. Then
$$
 J_k\le (1600/1431)^{1/3}\,(1060/169)^{k/3},
 \qquad \tfrac13\log_2(1060/169)=0.882989704\ldots <0.883.
 \tag{1}
$$
The [switch-chain theorem](GILBREATH-SWITCH-CHAINS.md) therefore admits the stronger estimate
$$
     \log F_s(d)=O\left(s\,d^{0.882990}\log(2d)\right)
                 =O\left(s\,d^{0.883}\right).
$$
Indeed store at most $2J_k$ switch times of $k$ bits each and a final direction per contributing peak. This keeps the same decoding proof. A sufficient one-peak contrast is now $\exp(Cd^{0.883})$. Even $s=o(d^{0.117})$ near-equal marked inputs per cone give subexponential amplification. For a tape of prime half-gaps, the [isolated-peak reduction](GILBREATH-NIM-ENTROPY.md) thus needs only $m>B\exp(Cd^{0.883})$. Given contrast $m/B\to\infty$ it applies through $d=c(\log(m/B))^{1/0.883}$ for a suitable absolute $c$, provided large sites are separated by more than $d$.

These statements control propagation and impose restrictions on divisible cuts. They leave open general cuts of small odd gcd.

## A chain is a ternary digit word with an order constraint

Choose a point uniformly from a nonempty chain of length $J$. Put $Z=2^k-1-X-Y$. Exactly one of $X,Y,Z$ has a one in each digit. Read the $k$ places from most significant to least. All three coordinates distinguish every point, $X,Y$ in increasing order and $Z$ in decreasing order.

At each length, a prefix of $Z$ determines the prefixes of **both** $X,Y$. Indeed their prefix integers have a fixed sum by disjointness, and both are nondecreasing on that interval of the chain. Thus in one prefix class of $Z$, the next place can have its one in $Z$ or in **one fixed** member of $\{X,Y\}$. The alternatives $X$ and $Y$ together would give incomparable prefix pairs.

Here is the extra restriction. Fix $A=X$ or $Y$, a place $i$, and one group with the same $A$ prefix through $i$ ending in one. It is a union of classes with the same $Z$ prefix through $i$. At most one of these classes comes from a parent $Z$ prefix through $i-1$ with **both** values of $Z_i$ present. Indeed such a parent must see $A_i$ go from zero to one, and the $A$ prefix through $i-1$ is fixed. Within that prefix there is only one such transition in the chain. Every other contributing parent has $Z_i=0$ forced. This is where strict chain order improves the three-popcount estimate.

## Charge two consecutive digits using relative entropy

Use base-two logarithms. For a Bernoulli parameter $v$ and reference $p$, put
$$
 K(v\mid p)=v\log(v/p)+(1-v)\log((1-v)/(1-p)).
$$
For every $t>0$,
$$
 K(v\mid p)\ge v\log t-\log(1-p+pt). \tag{2}
$$
Subtracting the right side gives the nonnegative relative entropy with reference $pt/(1-p+pt)$, by concavity of the logarithm. Use
$$
       p=13/40,\quad q=1-2p,\quad
       \beta=-\log(2p),\quad c=-\log(1-p^2).
$$
At each place use the conditional probability that the next bit is one **given that coordinate's own earlier bits**. Charge its relative entropy against $p$ for $X,Y$, against $q$ for $Z$, weighted by the prefix probability. Let $D$ be the sum over all coordinates, prefixes and places.

**Claim.** At every $i<k$ each of the groups above of probability $w$ pays at least $cw$, with no double counting across groups or places. For this calculation normalize its mass to one. Write $a$ for the fraction from the unique parent with both children, if present, and $b=1-a$. The other parents pay $b\beta$ at $Z_i$ since $K(0\mid q)=\beta$. Let $v$ be the conditional probability of $A_{i+1}=1$ over the entire group.

* If there is no distinguished child, or on it $A_{i+1}=0$ always, then $v\le b$. Use (2) with $t=2p$. The available cost is
$$
 b\beta+K(v\mid p)\ge (b-v)\beta-\log(1-p+2p^2)\ge c,
$$
since $p\le1/3$.
* Otherwise on that child the next set bit is in $A$ or $Z$. Write $u$ for the probability of $A_{i+1}=1$ there. We have $v\ge au$. When $u<1$ charge also $aK(1-u\mid q)=aK(u\mid 2p)$ from $Z_{i+1}$. By (2) at $t=1/2$ this pays at least $a(-u-\log(1-p))$. When $u=1$ the same lower bound is nonpositive, so charge **nothing** from $Z_{i+1}$. Use (2) at $t=2$ on $A_{i+1}$. Together the charges give at least
$$
 b\beta+v-\log(1+p)+a(-u-\log(1-p))
 \ge -\log(1+p)-\log(1-p)=c
$$
using $\beta\ge-\log(1-p)$.

The $A_{i+1}$ charges use disjoint own-prefix groups. The forced $Z_i=0$ charges also involve disjoint prefix classes, since their next one is in just one of $X,Y$. The extra $Z_{i+1}$ charge uses only classes with positive probability of $Z_{i+1}=1$. Those can never be charged as forced zeros at the following step. This proves the claim.

## Sum the charges

Write $r=k^{-1}\sum_i\Pr(Z_i=0)$ for $k\ge1$. Summing the claim yields $D\ge c(kr-1)$. On the other hand the conditional entropies for each coordinate sum to $\log J$ because the product of its conditional probabilities along any realized word is $1/J$. Counting ones and zeros across the three coordinates therefore gives exactly
$$
 D=-3\log J-k\big[r\log p+(2-r)\log(1-p)+(1-r)\log q+r\log(1-q)\big].
$$
Substitute the lower bound and collect terms:
$$
 3\log J\le c+k\left[(1-r)\log\frac1{(1-p)^2(1-2p)}
                    +r\log\frac{1+p}{2p^2}\right].
$$
The two denominators after inversion are $5103/32000$ and $169/1060$ respectively. The smaller is $169/1060$. Also $2^c=1600/1431$. This proves (1), with $k=0$ immediate. The decimal comparison is equivalent to $1060^{1000}<2^{2649}169^{1000}$. No asymptotic fitting to the small chain lengths is involved.

**Finite check.** Run `python3 -B gilbreath_switch_chains.py` in this directory. It checks the rational inequalities, both chain computations through $k=10$, the submask computation through $k=14$, and the alternating switch projections on small paths.

**Remaining question.** How much is lost by treating different colors independently? A near-extremal chain for one color imposes many ordered prefix transitions on the path. The path can only take one step per time, so translated masks sharing that path need not realize their individual optima.
