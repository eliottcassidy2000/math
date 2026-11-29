# Positive cutoff generating functions for Collatz delay records

The [inverse series](../collatz_total_record_generating_functions_20261129/README.md) describes which starts have hit 1. The [coalescence dictionary](../collatz_record_coalescence_sieve_20261129/README.md) compresses many parity prefixes. Adding a terminal tag makes the dictionary compute the exact first survivors at a prescribed ordinary time, without running any trajectory to 1. There is also a subtraction-free formula for the whole cutoff series.

Use $\tau(n)$ for ordinary hitting time of 1, with $\tau(n)=\infty$ if there is no hit. Set $G_K(z)=\sum_{\tau(n)\ge K}z^n$ and $r_K=\min\{n:\tau(n)\ge K\}$. Then $G_0=z/(1-z)$; all $r_K$ exist (consider powers of 2). A finite strict record with time $K$ occurs exactly when $r_{K+1}>r_K$, and its starting value is $r_K$.

## Cutoff cross-section

In the shortcut map, an even bit costs one ordinary step and an odd bit costs two. A shortcut word of length $j$, weight $h$, and offset $C$ acts as $y=(3^h n+C)/2^j$. It is realized on the unique residue $3^h n+C\equiv0\bmod 2^j$, by the parity-prefix bijection (see [Terras](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers)).

For $K>0$ stop the word at the first shortcut boundary of cost at least $K$. It has cost $c=j+h=K$, or cost $K+1$ with odd last bit. This second case means $K$ is between tripling and halving. Give the word terminal tag $t$ equal to its number of trailing zeros capped at 2, with the one-bit word 0 also placed in tag 2. Then the least allowed shortcut endpoint bound is $Y=3-t$:

* Terminal 1: endpoint 1 is impossible and endpoint 2 comes from 1 at time $c-2<K$.
* Terminal 10: endpoint 1 comes from 1 at time $c-3<K$; endpoint 2 comes from 4 on the final even step and could not have hit 1 earlier.
* Terminal 00 or singleton 0: an endpoint of 1 hits exactly at $K$. For terminal 00 the two earlier shortcut states are 4 and 2; for singleton 0 the earlier state is 2. For an endpoint of 2 after an even step the previous state is 4, so an earlier hit is impossible.

All endpoints above 2 are allowed because after a hit of 1 the shortcut orbit stays in $\{1,2\}$. Take $y_w$ to be the smallest integer $y\ge Y$ with $2^j y\equiv C\bmod 3^h$, and $n_w=(2^j y_w-C)/3^h$. This integer is positive: it realizes the word by the parity congruence, and a nonpositive start cannot map to a positive endpoint. All starts in the word's cutoff class are exactly $n_w+2^j q$ for $q\ge0$.

The first-boundary words are mutually prefix-free and exhaust the dyadic parity cylinders, so the progressions are disjoint and
$$
G_K(z)=\sum_{w}\frac{z^{n_w}}{1-z^{2^{j(w)}}}.
$$
For example, $r_{12}=7$: at ordinary time 11 its orbit is at 5, at 12 it is at 16, and at the shortcut boundary 13 it is at 8. Omitting overshoots loses this witness.

## A recurrence for the whole series or its first L terms

At a cost layer $c$, bucket words by $(h,\ C\bmod3^h,\ t)$, with $j=c-h$. Start with offset 0, cost 0, weight 0, tag 2. Even appending moves one layer forward with unchanged offset, and tag $\min(2,t+1)$. Odd appending moves two layers forward with offset $3C+2^j$, weight $h+1$, tag 0. In each destination merge the incoming offsets. All offsets in a bucket are distinct: identical offsets at the same depth and weight give identical starting residues, hence identical parity words.

Within a bucket let $M$ be the maximum offset, and let $b=(2^j y_w-M)/3^h$ (endpoint $y_w$ depends only on the bucket). Its contribution to a cutoff at which the bucket is a boundary is
$$
\frac{z^b P(z)}{1-z^{2^j}},\qquad P(z)=\sum_C z^{(M-C)/3^h}.
$$
There is an ordinary polynomial recurrence: each incoming bucket brings its polynomial unchanged in internal exponents, because an odd append multiplies both offset differences and the denominator $3^h$ by 3. If $f$ is the offset map on the incoming edge, translate the polynomial by multiplication with $z^{(M_{\rm new}-f(M_{\rm old}))/3^{h_{\rm new}}}$ and then add the incoming polynomials.

For the first $L$ starting integers above the cutoff, keep only the largest $L$ offsets in any bucket. Offset order is preserved by both update maps, so a dropped offset has at least $L$ larger offsets in the same destination along any future suffix. At the boundary, a dropped offset already has at least $L$ smaller starts from the same bucket. Arithmetic progressions from the kept terms supply any further candidates needed. In fact the initial starts from one bucket span less than $2^j$: every $C/3^h$ is a sum of some $2^i$ with coefficients at most $1/3$, so $0\le C/3^h<2^j/3$. Thus local enumeration can cycle through its kept starts in ascending order, adding $2^j$ after each cycle. Merge the local lists and keep the first $L$ globally. The case $L=1$ gives the record frontier directly. These are the least starts meeting a time threshold, not a ranking of starts by their final hitting times.

## Size and check

At cost $c$ there are at most $3\sum_h\min\{\binom{c-h}{h},3^h\}$ nonempty buckets. Write $g=\log_2 3$, $H$ for binary entropy, and $\theta$ for the solution of $H(\theta)=g\theta$ in $(1/2,1)$. Put $\lambda=\theta/(1+\theta)$ and $V(x)=(1-x)H(x/(1-x))$. Then $V(\lambda)=g\lambda$ and $V'(\lambda)=\log_2((1-\theta)^2/\theta)<0$. Split the sum at
$$
h_*=\left\lfloor \lambda c-\frac{\log_2 c}{2(g-V'(\lambda))}\right\rfloor.
$$
The lower part is geometric. In the upper part the successive binomial ratios $(c-2h)(c-2h-1)/[(c-h)(h+1)]$ are uniformly below 1 for sufficiently large $c$, since they decrease in $h$ over $0\le h\le(c-2)/2$ and at $h_*$ they converge to $2^{V'(\lambda)}<1$. Stirling on the first upper term gives $O(c^{-1/2}2^{cV((h_*+1)/c)})$; a Taylor expansion about $\lambda$ has error $O((\log c)^2/c)$ in the exponent and balances the geometric bound. Summing layers through $K+1$, the cost in arithmetic and dictionary operations for the first $L$ starts at every cutoff up to $K$ is
$$
O\!\left(L\,2^{0.5999568582\ldots K}/K^{0.2213714688\ldots}\right),
$$
excluding arithmetic bit costs and with constant-time dictionary access. One need only retain the current and next two cost layers, plus outputs. The bound is on this recurrence, not on how fast or far a Collatz orbit travels.

The standalone replay checks the minimum for all cutoffs through 36 and the first eight starts for all cutoffs through 22 against ordinary forward steps. At $K=22$ those starts are $25,27,31,33,39,41,43,47$. In particular 25 is removed by cutoff 24 and the minimum becomes 27. This calculation, the recurrence, and the positive series do not require the Collatz conjecture.

