# From the $4+6m$ lift to three simultaneous integer targets

**PROVED, with a FINITE-EXACT shell lemma.** Write $H$ for ordinary tournament Hamilton paths, and $K_j$ for ordered covers by $j$ paths with empty slots allowed. Thus $K_1=H$. There is a sharp failure of a natural way of multiplying the two [successor counts](chan-pak-natural-count-actions.md) by seven. One additional two-run placement in the lower response repairs the failure. With the repaired response, a single no-adjacent-ones word admits all the following operations.

* Prescribe three counts independently modulo $7^k$ using only $O(k)$ vertices, even with a specified central weight and Nim sum. Two of the counts have exact sevenfold companions. The three readings obey an additional compatibility condition precisely at 23.
* On either side of any sufficiently large real $X$ place such a paired count within $X^{\alpha+\epsilon}$ of $X$ and its septuple within $7X^{\alpha+\epsilon}$ of $7X$, where $\alpha=1-\tfrac12\log_4(4/3)=0.89624\ldots$. Prescribe up to $c_\epsilon\log X$ base-seven digits at the same time and keep three specified counts free of unintended small prime factors. The free middle retains its own weight and Nim sum.

The constant in the digit budget is small. Exact placement at arbitrary $p,7p$ remains **OPEN**. The [positive-proportion obstruction](chan-pak-carry-placements.md) concerns a different two-triangle family and the original transitive host.

## 1. Exact multiplier obstruction and a minimal repair

Substitute any nonempty tournament $E$ for one marked vertex of a fixed tournament, preserving every external comparison. Call the latter the shell. Let $Q_j$ count ordered **nonempty** path covers of $E$. A Hamilton path on the result has $j$ maximal runs in $E$. Replacing each by one token shows that the new count is $\sum c_j Q_j$ for nonnegative integers $c_j$. This response determines the coefficients uniquely, since $K_j=\sum_{i=1}^j\binom ji Q_i$ and on transitive $d$-vertex hosts $K_j=j^d$. Use the [universal shell catalogue](cauchy-chan-pak-universal-sevenfold-shells-through-eight.md).

We need the following responses. All columns evaluate on the **same** host.

| count | coefficients of $Q_1,Q_2,Q_3$ | ordinary formula | exact septuple by a universal shell |
|---|---|---|---|
| $M_-$ | 29,21,4 | $4K_3+9K_2-H$ | impossible |
| $M_+$ | 31,21,4 | $4K_3+9K_2+H$ | impossible |
| $R$ | 29,22,4 | $4K_3+10K_2-3H$ | yes |
| $S$ | 23,15,0 | $15K_2-7H$ | yes |

The first two differ by one physical arc and $2H$ in count. The last two are inherited from the catalogue. The [finite checker](../04-computation/experiments/chan_pak_seven_shells.py) gives actual masks for each paired shell, including the larger shells. Changing $M_-$ into $R$ is a move of one in the **response lattice**. It keeps both the singleton and three-run coefficients and is optimal in integer distance once impossibility for $M_-$ is known. It need not be a single arc edit.

**All orders.** A multiplier shell for either of the first two would itself have $203=7\cdot29$ or $217=7\cdot31$ paths by using a singleton. By ordinal multiplication and [THM-1370, the missing seven](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md), there is just one nonsingleton strong component. If the mark lies outside it the response is a multiple of $H$ alone. Otherwise all external singletons are irrelevant. By [THM-4744, inventory below 625](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md) and its [coefficient table](../04-computation/experiments/h_spectrum_multiplicities_20261021/strong_ears_225.out), the entire search now has 48 and 45 strong classes respectively.

The checker contains the 93 representatives as a certificate. It verifies strength, counts and pairwise nonisomorphism by canonicalization within invariant degree and neighbor degree cells. Thus the inventory sizes certify completeness without relying on the search that found the representatives. Count up through three tokens by subset recursion, forbidding consecutive tokens. For 203 there is no mark at all with $c_2=147$. For 217 there are four marked choices in the representatives, all with $c_3=0$ instead of 28. This rules out both target vectors. It says nothing against a different sevenfold construction for individual numerical outputs.

## 2. How 23 appears in the lift

The key cancellation is
$$
 D=R-M_-=K_2-2H,\qquad S-15D=23H . \tag{1}
$$
The first quantity counts ordered two-path covers with both slots nonempty. For a host of order $d$, cutting each spanning path gives $D\ge(d-1)H$. Thus equality of $R$ and $M_-$ as integers is impossible for $d>1$, even though it can be imposed to arbitrary precision at seven.

The determinant of $(H,K_2,K_3)\mapsto(R,S,M_-)$ has absolute value $4\cdot23$. Explicitly recover $H$ from (1), then $K_2=D+2H$ and $4K_3=R-10K_2+3H$. Over any modulus $q$ coprime to 30 the only compatibility test is
$$\gcd(q,23)\mid S-15(R-M_-).$$
When divisible by 23 there are exactly 23 preimage triples for each compatible output. The [three-cover theorem](chan-pak-seven-lift-three-covers.md) realizes every such triple on a legal one-apex word in width $O(\log(2q))$. In particular if $(R,S,M_-)=(p,p,7p)\bmod q$ the last numerator is $91p$, so demanding this particular third reading at 23 fails unless $23\mid p$. The exact septuple **of $R$** is always available regardless of the third reading.

At a transitive host of order $n$, $M_+=4\cdot3^n+9\cdot2^n+1$ and $R-M_-=2^n-2$. For $n=4+6m$ the original digit rule selects one $m\bmod7^k$ for every cofactor class. The same cofactor residue can now be put directly in $R$, with $7R$ exhibiting its next digit of divisibility and with $S,M_-$ independently controllable. Even $M_+$ can replace $M_-$ here at seven, using $S-15(R-M_+)=53H$. The new input is a word rather than an abbreviation for the old exponent. For uniform resolution over all $7^k$ classes, the largest required transitive exponent in that branch is $4+6(7^k-1)$, whereas the word construction needs only $O(k)$ vertices.

## 3. Keeping size, congruences and almost primality together

Fix $0<\epsilon<1-\alpha$. There are constants $\delta_\epsilon,\eta_\epsilon>0$ with the following property. For every sufficiently large $X$, either requested side of $X$, $1\le k\le\delta_\epsilon\log X$, and units $p,s,t\bmod7^k$, one may require
$$
 R\equiv p,\qquad S\equiv s,\qquad M_-/7\equiv t\pmod{7^k}
$$
with $7\parallel M_-$ and with **all** prime factors of $R,S,M_-/7$ exceeding $X^{\eta_\epsilon}$. The actual values $R$ and $M_-$ both lie strictly on the requested side within $X^{\alpha+\epsilon}$. The exact integer witnesses $7R,7S$ are retained. Only $7R$ is required to be near $7X$. In particular one can set $p=s=t$.

### Locating the free block

Use $E(w)$ from the three-cover theorem. For a word of length $N$ put $r=3/4$ and
$$
 A=\sum_{i=0}^{N-1} w_i r^i,\quad B=\sum_{j=0}^{N-1}(1-w_j)r^{N-1-j}.
$$
Its kernel formula gives
$$R,\ M_- = 3\cdot4^{N-1}AB+O(N3^N). \tag{2}$$
Indeed the $4^{d-1}$ term of $4K_3$ gives this product restricted to $i<j$. Extending to the remaining pairs costs $O(N3^N)$ by geometric summation. The $2^{d-1}$ term and the constant of $4K_3$ are within the same error, as are $K_2$ and $H$. The estimate is uniform over all words.

Let $Y=X\pm X^{\alpha+\epsilon}/2$ and choose the least $N\equiv3\bmod4$ with $4^N\ge X$. The real number $Y/(3\cdot4^N)$ lies inside the interval $[0,16/7]$ for large $X$. Every point of that interval has a no-adjacent-ones expansion in the powers $r^i$. Indeed the images under $x\mapsto rx$ and $x\mapsto1+r^2x$ cover it, and correspond to prefixing 0 and 10.

Choose a middle length $L=2^j-1$ as large as possible subject to $L\le\epsilon N$. Use $\lfloor(N-L)/2\rfloor$ prefix sites matching the expansion, changing the last prefix bit to zero, and set all remaining suffix sites to zero. Then $A$ differs from the desired number by $O(r^{(N-L)/2})$ and $B=4+O(r^{(N-L)/2})$. By (2) every legal middle gives both heights within $o(X^{\alpha+\epsilon})$ of $Y$. The error exponent from the free field is at most $\alpha+(1-\alpha)\epsilon+o(1)$.

Use the central weight and any assigned Nim sum on the $L$ middle sites numbered from 1. The proof of the three-cover theorem applies with these fixed ends. All packets fit inside the middle, and exterior interactions contribute only linear twists. For the exceptional character the six position sums acquire a fixed shift and permutation. The weight, Nim and alternating-sum argument operates on the middle sites. Choose the alternating sum there so the full word has $H$ a unit at three. Thus $R,S,M_-$ are units there as well. All three counts are odd.

### Sieving within the selected digits

Set $Q=7^{k+1}$. Lift the first two desired residues arbitrarily to units modulo $Q$ and take $M_-\equiv7t\bmod Q$. By section 2 this specifies one triple of covers. Conditional on the middle weight, Nim sum and alternating sum just chosen, its probability is $\gg Q^{-3}$. For each squarefree $d$ prime to 210 with $Qd\le2^{cL}$, the triple modulo $d$ is uniform after this restriction, up to exponentially small absolute error per residue. To see the cancellation explicitly, the only potentially large nontrivial characters in the proof of the three-cover theorem have conductor seven. In Fourier inversion at $Qd$ these depend solely on the fixed component at $Q$. Their contribution, including the trivial character, is the same in the denominator up to the factor $d^{-3}$. Shrink $c$ and $\delta_\epsilon$ to absorb the cost of division by the prescribed mass. By section 6 there, adding **one** test $5\mid R$, $5\mid S$ or $5\mid M_-$ multiplies the main term by $1/5$ with the same error bound.

For a prime $\ell\nmid210$ the exclusion $R S M_-\equiv0\bmod\ell$ consists of three planes of density $g(\ell)=3/\ell+O(\ell^{-2})<1$. In the coordinates $(H,K_2,K_3)$ every pair of coefficient rows is independent at these primes, including 23. Thus the estimate follows by inclusion-exclusion even where the three rows are dependent. CRT gives $g(d)=\prod_{\ell\mid d}g(\ell)$ for the joint divisibility tests. The total error up to level $2^{c' L}$ is exponentially small for sufficiently small $c'>0$, summing at most $d^3$ residues per $d$.

Use the [fundamental lemma of the combinatorial sieve](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) in dimension three as in the [simultaneous count sieve](chan-pak-twelve-count-sieve.md). Sieve to $z=2^{c'L/u_0}$ for a sufficiently large absolute $u_0$. With $V=\prod_{\ell\le z,\ \ell\nmid210}(1-g(\ell))\asymp L^{-3}$, at least $0.9V$ of the conditional sample survives. For each individual test of divisibility by five the upper bound on the fraction surviving and satisfying it is $1.1V/5$, absorbing the summed errors. Subtract all three. A positive proportion on the scale $V$ remains, without any independence assumption between the three tests at five. This proves section 3 since $L\gg_\epsilon\log X$. There are $\gg_\epsilon \phi^L/(L^{9/2}Q^3)$ surviving words, without an assertion of injectivity for the individual heights.

### The same base-seven digits on both sides of the flip

A second form of the result synchronizes the **original** lift with both successor readings. For any chosen unit $p\bmod 7^k$ one can simultaneously impose
$$
 R\equiv M_-/7\equiv M_+/7\equiv p \pmod{7^k},\qquad 7\parallel M_-,\quad 7\parallel M_+ .
$$
All three integers $R,M_-,M_+$ lie in the same one-sided window of section 3. All four $R,S,M_-/7,M_+/7$ have only prime factors above $X^{\eta_\epsilon}$ after adjusting the constants. Both $7R$ and $7S$ are still attained. Under the unique inverse of the original $4+6m$ map the three congruent values have the identical first $k$ parameter digits. The quotients are arithmetic readings. The construction itself supplies the undivided counts.

Indeed lift $p$ to a unit $p_0\bmod Q$ and prescribe $R=p_0$, $M_-=M_+=7p_0$ there. This determines $H=0$, $K_2=-6p_0$ and $4K_3=61p_0$ modulo $Q$. In particular $S=-90p_0$ is a unit at seven. Here the equality of the two residues $M_-,M_+$ forces a **nonzero** physical half-gap $H$ divisible by $7^{k+1}$. Thus matching more digits on both sides increases the minimum size of that gap.

Repeat the argument in dimension four. The extra form $M_+$ is a unit at three, its row is pairwise independent of the others modulo primes above seven, and the marginal test at five still applies. The same sieve with the fundamental-lemma tolerance chosen below $0.05$ gives a surviving relative factor at least $0.95-4(1.05)/5>0$ times the dimension-four product. In the length-31 weight-eight census there are 14 words of Nim sum 23 satisfying this common first-digit condition for some unit $p\bmod7$.

## 4. One word gives four primes

**FINITE-EXACT.** Take the length-31 apex word with ones at the one-based sites $1,4,7,9,11,21,28,30$. Its weight is eight, its Nim sum is 23 and it has no neighboring ones.

| quantity | value | attained septuple |
|---|---:|---:|
| $H$ | 845010373 | |
| $R$ | 16847490479149510357 | 117932433354046572499 |
| $S$ | 5989859630460149 | 41929017413221043 |
| $M_-/7$ | 2406727308067118417 | 16847091156469828919 |

The four middle entries are prime. For each $n$ the checker supplies the full factorization of $n-1$, trial-divides its small prime factors, and gives a base of order $n-1$ modulo each prime divisor of $n$ by the Lucas criterion. Thus each such divisor is at least $n$. The last entry in the right column is the actual count $M_-$. No assertion of an ordinary realization of that last cofactor follows from division alone.

## 5. What still prevents the exact hit?

**PROVED sparsity of the whole one-apex family.** Even allowing all widths and all legal weights, there are only $O(X^{\log_4\phi})$ distinct values up to $X$ among $R,M_\pm$ and their fixed multiples or integral sevenths, and $O(X^{\log_3\phi})$ among $S$ and its septuples. Here $\phi=(1+\sqrt5)/2$. In particular no choice of carries within this family can hit every prime. The estimates imply integer gaps of order at least $X^{1-\log_4\phi}$ somewhere in every $[X,2X]$ for the first family.

To see this, remove $a$ leading zeros and $b$ trailing ones from a word of length $N$, leaving a middle of length $m$. If no inversion remains the board is transitive, producing at most logarithmically many heights. Otherwise its first and last surviving bits give an inversion of distance $m-1$. In (3) of the [kernel proof](chan-pak-seven-lift-three-covers.md) this single term gives
$$K_3\gg 3^{a+b}4^m,\qquad K_2\gg 2^{a+b}3^m.$$
Also $K_2\ge2H$, so $R,M_\pm\ge4K_3$ and $S\ge 11K_2$. For fixed $a+b=j$ the number of words within the first size budget is $O((j+1)(X/3^j)^{\log_4\phi})$ by summing the legal middle counts through the largest possible $m$. Sum the geometric tail over $j$ and argue similarly for $S$. With arbitrary binary middles the same proof replaces $\phi$ by 2. All exponents are strictly less than one. This is an obstruction for these explicit readings on one-apex hosts, without restricting the general shell operation on arbitrary hosts.

The binary change of one coefficient has a measurable integer cost. Even between two near readings, $R-M_-=K_2-2H$ is positive and can be large. The digit theorem controls this cost modulo powers of seven. It does not force it to be small in the ordinary absolute value. In the construction of section 3 the available modulus is much shorter than the interval width, so multiple lifts remain possible. A solution by congruence and approximation would have to lock the remainder to the correct integer lift or give an independent count of exact fibers.

The [matched-prefix obstruction](chan-pak-carry-placements.md) shows why a further scalar restriction on the two fixed 3-to-5 prefix matches cannot suffice. The construction here varies the full host and its three cover coordinates. It avoids that particular restriction, while leaving the exact integer problem open.

Run `python3 -B 04-computation/experiments/chan_pak_seven_shells.py` for the universal-shell certificates and `python3 -B 04-computation/experiments/chan_pak_seven_lift.py` for the kernel, finite-field and Nim calculations. The interval and sieve statements are asymptotic proofs.
