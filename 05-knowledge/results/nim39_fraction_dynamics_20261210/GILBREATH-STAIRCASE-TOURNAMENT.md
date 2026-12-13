# The staircase has a sharp Fibonacci bound and an exact tournament test

Take the positive integer half-gaps $g_i$ between successive odd primes, starting at $3$, or any positive integer tape. Write $D$ for adjacent absolute difference and

$$X(i,j)=(D^{j-i-1}g)_i,\qquad 0\le i<j\le N.$$

The cell at $(i,t)$ corresponds to the half-open interval $[i,j)$ of gaps with $j=i+t+1$. Orange means $X\ge2$. The proposed unit-slope protection says $t<i$ for every orange cell, or $j\le2i$. This would keep an expanding wedge binary and imply Gilbreath by the [left boundary recurrence](GILBREATH-BOUNDARY-FRONT.md). It is strictly stronger as a predicate on tapes. For $g=(1,2,4,3,3,3,\ldots)$ the first difference row starts $1,2,1,0,\ldots$ and its next row is binary forever. The left edge is safe and $(1,1)$ is orange.

## One weighted comparison tests the whole finite wedge

**PROVED for any tape.** At each right endpoint $j$ take $b_j=\lfloor(j-1)/2\rfloor$ and $B_j=X(b_j,j)$, the first cell outside the permitted staircase when going down-left from the top. In ordinary coordinates these heights are the pairs at $(m,m)$ and $(m,m+1)$ for $m\ge0$. The whole exterior is binary iff all $B_j$ are binary. In fact $b_j-b_{j-1}$ is zero or one, so every cell farther left is a difference of two previously protected values, by induction on $j$ and then downward on $i$.

Read $\theta_j=B_j\bmod 2$. This requires only parity data from the input since $D$ reduces to adjacent XOR. At each **allowed** cell $j\le2i$ retain one oriented comparison margin at its depth,

$$\lambda_{i,j}=(X(i-1,j-1)-X(i,j))_+.$$

This is a genuine height comparison. Equal values contribute zero. In each row the distinct height classes form a transitive tournament and the numerical margins retain the size of the losses. No orientation within a tie is needed. Put

$$w_{k,j}=\binom{k+1-j+\lfloor(j-1)/2\rfloor}{\lfloor(j-1)/2\rfloor},\qquad
M_k(\theta)=\sum_{j=1}^{k+1}w_{k,j}\theta_j.$$

Then for each $0\le k<N$,

$$
g_k+2\!\sum_{i<j\le\min(2i,k+1)}\binom{k-i}{j-1-i}\lambda_{i,j}
-M_k(\theta)
=2\sum_{j=1}^{k+1}w_{k,j}\lfloor B_j/2\rfloor.
$$

All $w_{k,j}$ are positive. Thus the left side is nonnegative, and **equality at the single index $k=N-1$ certifies the entire protected wedge**. Its first positive value identifies the earliest failing endpoint. Even after a failure this quantity never decreases with $k$.

Indeed the elementary difference identity gives the exact update toward the top,

$$X(i,j)=X(i-1,j)+X(i-1,j-1)-2\lambda_{i,j}.$$

A unit at an allowed cell travels to $(k,k+1)$ by increasing the first index by one and the second by zero or one. Every such path stays allowed. Exactly $j-1-i$ of its $k-i$ steps leave the second index unchanged. For a source at $(b_j,j)$ the first step may freely choose either direction when $j$ is odd. When $j$ is even, increasing the second index immediately would land on the next prescribed boundary value, so the first step must hold that index fixed. The two binomial counts are precisely $w_{k,j}$. This proves the identity by linear expansion with the displayed margins as inhomogeneous terms.

There is a version with small integer coefficients. At step $k$ set $b=b_{k+1}$. Telescoping just one column gives

$$g_k+2\sum_{i=b+1}^k\lambda_{i,k+1}
=B_{k+1}+\sum_{i=b}^{k-1}X(i,k).$$

So the next half-gap plus twice the sum of the downward margins must fit the previous column sum plus one. The exact condition is necessary and sufficient for the next exterior reading to be binary. This reduces the prime problem to bounding oriented losses computed within the proposed cover and its preceding boundary.

## Collatz bits choose a pair of simplex towers

**PROVED.** For each binary word $\theta$ with $\theta_1=1$, the sequence $M_k(\theta)$ is the pointwise largest positive tape with that boundary word and protected wedge. Prescribe $B_j=\theta_j$, fill the allowed cells by the two-term sum in the update, and take the top row. Taking absolute differences recovers all prescribed heights because each new sum is at least the previous summand. All top entries are positive by the contribution from $j=1$. Every margin vanishes. The inequality above applied to a protected tape proves maximality. For all ones the maximum at index $k$ forces the entire maximizing prefix, since every preceding bit and every interior margin has positive weight.

The generating function displays exactly the two shifted columns for each simplex dimension,

$$\sum_{k\ge0}M_k(\theta)z^k
=\sum_{m\ge0}\frac{\theta_{2m+1}z^{2m}+\theta_{2m+2}z^{2m+1}}{(1-z)^{m+1}}.$$

Each column is the result of $m+1$ inclusive prefix sums of a unit at the indicated position. Setting one bit to zero deletes that entire tower, as in the [punctured shape calculation](GILBREATH-FIGURATE-PRIME-CHAMBERS.md). With $F_0=0,F_1=1$, the three particular words give

| Boundary word | Generating function | Maximum half-gaps |
|---|---|---|
| $111\ldots$ | $(1+z)/(1-z-z^2)$ | $F_{k+2}$ |
| $1010\ldots$ | $1/(1-z-z^2)$ | $F_{k+1}$ |
| $100100\ldots$ | $((1-z)^2+z^3(1-z))/((1-z)^3-z^6)$ | $1,1,1,2,3,4,6,10,\ldots$ |

The last two words are the parities of the halved and standard Collatz cycles from one. Generally the map from the first $N$ gap parities to these $N$ boundary bits is triangular with diagonal one, since $g_{j-1}$ occurs once in the parity of $X(b_j,j)$. The [halved Collatz parity code](GILBREATH-BOUNDARY-FRONT.md) therefore gives a unique residue modulo $2^N$, compatibly a two-adic input on infinite tapes. A generic input need not be a positive ordinary integer. This couples the actual observations to a Collatz itinerary and counts exactly how much height the itinerary permits.

For polynomially bounded gaps, evaluating the full identity at $z=1/2$ gives the convergent formula

$$\sum_{k\ge0}2^{-k}g_k+4\sum_{i\ge1}2^{-i}\sum_{j=i+1}^{2i}\lambda_{i,j}
=\sum_{m\ge0}2^{-m}(2B_{2m+1}+B_{2m+2}).$$

Every depth in a fixed allowed column has the same weight. Replacing $B$ by the parity word on the right gives equality precisely under protection. Indeed the kernel of one margin before multiplying by two is $z^{j-1}/(1-z)^{j-i}$, equal to $2^{1-i}$ at the half point. The heights are bounded by the maximum input in their interval, giving convergence under the stated hypothesis.

**Failure boundary.** The uncorrected inequalities $g_k\le M_k(\theta)$ alone miss $(1,2,1,4)$. Its frontier is $(1,1,1,2)$ and $M=(1,2,3,4)$. Actual folding spent the surplus. The prime conjecture still requires a proof controlling those losses.

## The sharper slope seen in the prime triangle

The same expansion gives the exact maximum for the stronger family $i>0$, $pt\le i$ for every orange cell, where $p$ is a positive integer. The allowed bound is $U(0)=0$ and $U(i)=i+1+\lfloor i/p\rfloor$ for $i\ge1$. In the preceding proofs replace $2i$ by $U(i)$ and take $b_j=\max\{i:U(i)<j\}$. The new simplex rank in $w_{k,j}$ is

$$j-1-b_{j+1}=\lfloor j/(p+1)\rfloor.$$

Indeed $b_{j+1}=\lceil pj/(p+1)\rceil-1$. A source on the boundary has to make a first horizontal step exactly when $b_{j+1}=b_j+1$, which accounts for using the *next* index in the rank. The two-term sum reconstruction still works, as $b_j\le j-2$ for $j\ge2$ and the boundary moves by at most one. At all ones the pointwise largest top tape has generating function

$$\sum_{j\ge1}\frac{z^{j-1}}{(1-z)^{1+\lfloor j/(p+1)\rfloor}}
=\frac1{(1-z)(1-z-z^{p+1})}.$$

To sum, include $j=0$, group in blocks of length $p+1$, then subtract that initial term. Thus the observed $p=3$ slope has a four-column simplex expansion and maximum beginning $1,2,3,4,6,9,13,18$. The exact margin criterion at that slope uses the new ranks and its own boundary readings.

## An unconditional aperiodicity theorem for the primes

**PROVED using the consecutive-prime tuple theorem.** For the actual prime half-gaps, the boundary parity word at the unit slope, and at *every* slope $pt\le i$ above, is not eventually periodic. The corresponding halved Collatz orbit in the two-adic integers never repeats a state. This is an assertion about the encoded input. Its membership in the positive ordinary integers is unknown.

To see this, reduce the weighted margin identity modulo two. The loss terms and the excess terms both disappear even when a wedge fails. Put $r_j=\lfloor(j-1)/2\rfloor$ at the unit slope and $r_j=\lfloor j/(p+1)\rfloor$ for the second family. In $\mathbb F_2[[z]]$ one gets

$$
\sum_{k\ge0}(g_k\bmod2)z^k
=\sum_{j\ge1}\theta_j\frac{z^{j-1}}{(1+z)^{1+r_j}}.
$$

If the boundary word eventually repeated, take a period $L$ also divisible by two or by $p+1$, respectively. Each residue class in the tail on the right would be a geometric series with common ratio $z^L/(1+z)^{r_{j+L}-r_j}$ and constant rank increment. The left side would then be rational. Coefficients of a rational series over a finite field are eventually periodic by the fixed finite recurrence and finitely many states.

The [consecutive-prime block construction](GILBREATH-FIGURATE-PRIME-CHAMBERS.md) with raw gaps divisible by four gives arbitrarily long runs of even half-gaps arbitrarily far out. Thus eventual periodicity would mean eventually *all* half-gaps are even. The odd primes would eventually occupy just one residue modulo four. Both residues occur infinitely often. Given a product $P$ of any finite list of odd primes, $4P-1$ has a new prime factor congruent to three modulo four, and every prime factor of $(2P)^2+1$ is new and one modulo four by the order of $2P$. This contradiction proves the assertion. A repeated Collatz state would repeat the entire subsequent parity itinerary. [Banks, Freiberg and Turnage-Butterbaugh, consecutive primes in tuples](https://arxiv.org/abs/1311.7003)

## The tournament of the minimal Young cover

**PROVED.** Give the $N+1$ ordered prime endpoints the following pairwise observable. For $i<j$, ask whether some orange interval contains $[i,j)$. If so orient $j\to i$, otherwise $i\to j$. This gauge gives earlier endpoints priority unless one orange witness spans both. The observable has no ties. It records exactly the union of the top-attached staircases of all orange cells. The inclusion-maximal witnesses form the unique irredundant list if the generators must themselves be orange. Containment in any larger interval ideal is preserved. Internal holes, exact heights and even the prime labels are lost.

Let $R_i$ be the largest covered right endpoint from $i$, with default $i$. These $R_i$ are nondecreasing by interval containment. Let $L_i$ be the first $a\le i$ with $R_a\ge i$. The endpoint score is

$$d_i^+=N-R_i+i-L_i.$$

The later wins are all $j>R_i$ and the earlier wins are exactly $L_i,\ldots,i-1$. Hence **the ordered tournament scores recover the whole cover**. Scan from the left, taking $L_i$ from previously recovered endpoints and defaulting to $i$ if none reaches $i$. Then $R_i=N+i-L_i-d_i^+$. The scan is linear because $L_i$ never decreases. The wall condition is $d_i^+\ge N-i-L_i$ at every vertex. The marked order matters, as the two one-gap tapes $(1)$ and $(2)$ have isomorphic tournaments with opposite protection. This specializes the [two Young staircases of a marked order](../simplex_tournament_mod18_20261205/TWO-STAIRCASES-LINE-ALGEBRA.md) to the ideal forced by an absolute-difference array.

**Sharp query theorem.** Let $U(0)=0$ and $U$ be any strictly increasing integer function. Test whether all orange cells satisfy $j\le U(i)$. Among individual pair-orientation queries the worst-case exact deterministic cost, including adaptive strategies, is

$$m=\#\{0\le i<N: U(i)<N\}.$$

Indeed query just $[i,U(i)+1)$ when it exists. These are the minimal forbidden intervals. For the matching lower bound, *all* $2^m$ choices of reversing these arcs independently occur, with every allowed interval orange and every other forbidden interval cold. This is realizable even as raw orange masks before taking the ideal.

To construct them set $b_j=\max\{i:U(i)<j\}$. It rises by zero or one. At the birth $j=U(i)+1$ of a new boundary index set $X(i,j)$ to one plus its chosen bit. At every repeated boundary index prescribe one. Fill the remaining cells to the right by positive sums as above. Every allowed cell is at least two, because the first one adds two positive readings, then all subsequent additions are positive. For cells left of the boundary, if $b$ rises, the first difference compares the new prescribed value to the old prescribed value, both in $\{1,2\}$. If $b$ stays fixed, the new prescribed one meets a binary cell on its left in the previous column. In both cases induction keeps the remaining exterior binary. This proves realizability for the whole independent family. On the all-zero choice, skipping even one queried bit leaves a single-change counterexample with the same transcript. For $U(i)=2i$ the minimum is $\lceil N/2\rceil$. These tapes can grow exponentially. A bank designed only for the actual primes has further arithmetic information.

## Prime measurements

**FINITE-EXACT.** Index the odd primes from $3$. For both complete triangular prefixes below every orange cell has $i>0$ and $3t\le i$. The only contacts with $3t=i$ are $(21,7)$ and $(24,8)$. The first row of the table is the full triangle on the photograph's 159 top gaps. The photograph's rectangular crop also includes cells requiring later top entries.

| Gaps | Last prime | Orange cells | Covered cells | Maximal witnesses | First binary row | Cyclic triples |
|---:|---:|---:|---:|---:|---:|---:|
| 159 | 947 | 489 | 890 | 58 | 14 | 2,542 |
| 100,000 | 1,299,743 | 826,181 | 1,797,125 | 33,362 | 96 | 15,426,617 |

Cyclic triples equal $\binom{N+1}3-\sum_i\binom{d_i^+}2$, since each transitive triple is counted at its source. The check stops at a fully binary row of the finite triangle, whose descendants are all binary. The infinite prime wedge remains **OPEN**.

Run `python3 -B gilbreath_staircase_tournament.py` here. It checks the coefficient and protection formulas on all $4^6$ positive tapes on $1,2,3,4$, all 8,484 choices of six increments in $1,2,3$ and their boundary masks, both Fibonacci extremizers through length 80, the prime tables and score reconstruction. [Checker](gilbreath_staircase_tournament.py)
