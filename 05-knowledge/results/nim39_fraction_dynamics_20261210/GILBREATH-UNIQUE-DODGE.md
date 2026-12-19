# Which turns still have two possible continuations?

**PROVED.** A sieve on the two signs in each prime bin gives a set of possible **dates**, independent of any guessed direction word. Starting at an odd apex and going backwards, every date off this set has just one possible odd parent given the later choices. On the set there are always two choices in the binary model with just the individual site constraints. The computation uses intersection and union in the order of the binary digits. An integer winner and the mod-three tests impose further constraints.

For a hypothetical late first failure at two from six, sieving alternate labels through **359** already makes the entire orientation unique if we know the odd-parent directions down to gap row three. With a growing sieve we can omit order $\log N$ initial directions. This is uniqueness **given** a suffix. It does not predict which suffix the primes use.

## The two clocks

Let $N$ consecutive prime vertices above 3 have ordered bins $K_i$ and labels
$$
 q_i=6K_i-1+2z_i,\qquad f_i=(q_i-1)/2\bmod2,\qquad 0\le i<N.
$$
Switching $z_i$ flips $f_i$. The gaps $g_i=(q_{i+1}-q_i)/2$ have absolute-difference rows $A(t)=D^tg$. Their parities are $\Delta^{t+1}f$ with $\Delta=1+S$ and forward shift $S$. Put $s=N-2$. Keep the ordered bins and any individual sign restrictions, leaving both signs open on $U$. Initially ignore ordering within repeated bins. Restrict to an odd apex $A(s,0)$, assuming such a binary assignment exists.

At step $j=s,\ldots,1$ follow the unique odd parent on row $j-1$. Read one extra bit $f_0$ at date zero. This is the parity path of [odd parents](GILBREATH-ODD-PARENT.md). It tracks the marked three exactly on a free plateau, and goes to the **loser** at the payment $4\to3$.

For any nonzero binary word $b$ define its Newton degree
$$
     d(b)=\max\{j<N:(\Delta^j b)_0=1\}.
$$
Let $J_N(U)$ consist of degrees of all nonzero words supported on $U$. The rule is as follows.

* At each date $0\le j\le s$, after **any realizable later history**, both reads are possible exactly when $j\in J_N(U)$. Otherwise the read is forced.
* $|J_N(U)|=|U|$. Degree $N-1$ is the apex bit and is discarded from the branching dates. It is present exactly if a site $i$ with $i\mathbin{\&}(N-1)=i$ is unlocked.
* For $N=2h$ dyadic, split $U$ into its two halves $U_0,U_1$ translated to $[0,h)$. Then
$$
 J_{2h}(U)=J_h(U_0\cap U_1)\ \cup\ \big(h+J_h(U_0\cup U_1)\big).
$$
At $N=1$ return $U$. At other lengths pad to the next dyadic size with **unlocked** extra sites, apply the recursion and discard degrees $\ge N$. The algorithm takes $O(N\log N)$ binary operations and $O(N)$ space.

**Proof.** Two different words with the same odd apex have last differing read exactly at $j=d(f+f')$. Indeed the Newton coefficients $(\Delta^j b)_0$ invert by the triangular Pascal matrix, so $\Delta^j b$ is identically one for $j=d(b)$ and all higher rows agree. At this step, the two adjacent bits under the common odd cell are complemented, interchanging the parent. At degree zero only the final extra bit changes. Conversely adding **any** such difference supported on $U$ with degree $j<N-1$ works at every history. The apex and all later reads are fixed. This also proves that the number of choices is independent of the observed values on locked sites. The dimension of the space supported on $U$ increases by one precisely at its possible leading degrees when filtered by degree, proving the count.

On a double block the high coefficients of the Pascal transform are the transform of the XOR of its halves by $\Delta^h=1+S^h$. This XOR is arbitrary on the union. If it vanishes, the common half is arbitrary on the intersection. Padding works because a degree below $N$ extends uniquely by the same Newton polynomial, and restriction preserves those leading coefficients. This proves the recursion. It also shows that $J_N$ is closed under turning any zero bit into one while staying below $N$ (use monotonicity in $U$ for the high bit).

For a dyadic $P\le N$, **all** dates below $P$ are forced precisely if each residue modulo $P$ contains a locked site. Indeed a difference of degree below $P$ is $P$-periodic, and conversely every word of that period has degree below $P$. A single fully unlocked progression realizes a difference by its indicator. This is an exact hostile test for a proposed stronger cutoff.

## The sharp cost of a change

**PROVED.** For $0\le j<N$ the minimum distance between words whose last differing Newton coefficient is $j$ is
$$
 W(N,j)=\#\{0\le i<N:i\mathbin{\&}j=j\}
       \ \ge\ (N-j)2^{-\operatorname{popcount}(j)}.
$$
The minimum is attained by the Lucas word $\binom ij\bmod2$. For $j<N-1$ adding it to any word of odd apex realizes the same distance and the specified last differing read, before imposing locks.

For the lower bound on minimum distance split the Newton expansion at even and odd **arguments**. At degree $2d$ both restrictions have leading coefficient one at $d$. At degree $2d+1$ exactly one does, since its coefficient toggles between the two. Use induction on the lengths, taking the shorter restriction in the latter case since $W$ is monotone in its first argument. Set $W(n,d)=0$ for $n\le d$ when a restriction is too short. These are exactly the counts for the Lucas word by its low digit. Finally clear the bits of $j$ in all integers below $N-j$, then OR with $j$. This maps into the counted set with multiplicities at most $2^{\operatorname{popcount}(j)}$.

A more local obstruction is that **every** translated Sierpiński test $\{a+i:i\subseteq_{\rm bit}j\}$, $0\le a<N-j$, contains an odd number of changes. This is just $\Delta^j(f+f')=1$. A single entirely locked test precludes branching. The intersection and union rule also combines different tests. The weight here counts set bits, unlike the runs of ones used to [price turns](GILBREATH-DODGE-LOCATIONS.md).

## Consecutive primes lock the low dates

Use the terminal $N=s+2$ vertices above $X=A(s,n-s)$ of the [last-one construction](GILBREATH-FOUR-DATES.md#at-the-wall-the-last-unit-comes-separately) and renumber locally. Thus $N=n^{1-o(1)}$ and the largest prime is $n^{1+o(1)}$. Test each prospective label for divisibility by primes $5\le p\le Z$, allowing equality to $p$. A site is unlocked if both labels pass. One always passes because the real prime does. The following statements concern the actual ordered bins and use **no** conjecture about distribution in progressions of prime *ranks*.

**PROVED using the fixed-modulus prime interval input of [log mismatch](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line).** For fixed $Z$,
$$
       |U|/N=\prod_{5\le p\le Z,\ p\ {\rm prime}}\frac{p-2}{p-1}+o(1).
$$
Split the true primes by sign modulo six. The other label is $q+2$ or $q-2$. In each reduced residue system modulo $p$ exactly one further class is forbidden. Use the Chinese remainder theorem and prime counts for the fixed product modulus. The prime-value interval has length $Y\ge2(N-1)$, which exceeds the required endpoint power $7/12+\eta$ for small fixed $\eta$. For an interval extending below half its endpoint ordinary fixed-modulus PNT suffices. In particular $Y\asymp N\log N$. Equalities at small tested primes cost $O_Z(1)$.

The product first drops below $1/4$ at 359, to $0.249792331169\ldots$. Thus even a wrong history with the same odd apex and all directions $j>3$ as the truth violates at least $(1/4-0.249792332-o(1))N$ site tests, since its degree is at most three. A different way to specify these directions in the six-through-four case is to give the entrance date $k>3$, the free directions after it, and the side of the incoming four. By [the straight odd-parent segment](GILBREATH-ODD-PARENT.md#the-two-paths-disagree-at-the-payment), the opposite parent at $k$ determines the entire straight segment down to row three. The common suffix $j>3$ itself requires no knowledge of $k$.

**PROVED with the large sieve and Mertens estimates used in [rare cuts](GILBREATH-RARE-CUTS.md#counting-the-free-cuts).** For $Z=N^{1/64}$ one has
$$
                        |U|\ll N/\log N .
$$
Discard $O(Z)$ small exceptional labels. For each of the two offsets $\pm2$ there are two forbidden residues at each prime $5\le p\le Z$ on an interval of length $Y$. In the cited large sieve divide $O(Y)$ by the sum of $\prod_{p\mid d}2/(p-2)$ over squarefree $d\le\sqrt Y$ supported there. The unrestricted product is $\asymp(\log Z)^2$. Its normalized mean of $\log d$ is $\sum 2\log p/p=2\log Z+O(1)$, so at least half the mass survives truncation. Sum over the two offsets.

In particular the binary histories have only $O(N/\log N)$ possibly branching dates **in total**. For some absolute $c>0$ all dates $j\le c\log N$ are forced by the later directions. More generally a last disagreement at $j\le(1-\delta)N$ costs
$$
                    \operatorname{popcount}(j)\ge\log_2\log N-O_\delta(1)
$$
for fixed $\delta>0$, by the sharp distance bound. The dyadic progression criterion above shows what more is needed to force all dates up through a growing power by this method.

## An irreversible discrepancy even with a moving entrance

**PROVED on ordered bins.** Suppose a candidate has $A(k-1)\equiv1\bmod3$ everywhere, as required for a free three entered from four by [three seeds](GILBREATH-THREE-SEEDS.md). Fix $1\le k\le K<N$. On **every** packet of $K+1$ vertices the last row with any nonzero entry modulo three is exactly $k-1$. The entire next row, if present, is divisible by three and this persists. Hence two such candidates, even at initially different depths $\le K$, which agree on a packet must have the same $k$. Then they agree everywhere. Sliding by one vertex, flipping the new candidate endpoint changes its gap by one, and each absolute fold preserves adjacency, so at most one extension can give residue one. This works in both directions.

Consequently with the growing sieve and $K\le c'\log N$ for sufficiently small absolute $c'$, **at most one** wheel-surviving ordered candidate exists across all such depths, even **without** any supplied directions. Otherwise disagreements hit every one of $\lfloor N/(K+1)\rfloor$ disjoint packets but lie in $U$. For a fixed proposed $k$ a failed residue on a required window cannot be evaded by a turn that still has to include that window. A failed *next-move* parity test can be evaded, as in the [two prime dodges](GILBREATH-DODGE-LOCATIONS.md#two-consecutive-dodges-on-primes).

This is the link to [Rule 30's unique plateau continuation](RULE30-NIM-PLATEAU.md). There a deficient observation at fixed width constrains the next center bit forward in time. Here it is a fixed later history that forces earlier odd choices, or a packet that forces the neighboring bin signs outwards. In each case a discrepancy can discard a proposed continuation. **OPEN** is proving the real sequence must incur one. The available upper bound on entrance depth is $n^{17/30+o(1)}$, much larger than logarithmic, and even a unique admissible reconstruction may be the true tape. The binary choices are not automatically free integer moves.

## A uniquely reconstructed three that dodges both ties

**FINITE-EXACT.** Take the ten vertices supporting $X$ on row eight of the [two-dodge block](GILBREATH-DODGE-LOCATIONS.md#two-consecutive-dodges-on-primes), from 12,275,021,753 to 12,275,021,833. Keep just their ordered bins. Strict ordering fixes the last twin pair. Excluding multiples of five leaves only sites $1,3,7$ unlocked, counting from zero. The odd apex reads sites $0,1,8,9$ since $9=1001_2$, so it fixes site 1.

The four remaining histories differ from the actual one by flipping any subset of $\{3,7\}$. Demand an all-one residue row $A(k-1)\bmod3$ at **some** date $1\le k\le8$, without specifying a source, a direction or an entrance date. The only surviving pair is the real orientation with $k=2$. Its row one is $(1,1,4,1,1,4,1,4)$. Each of the other three histories has integer apex one, which is impossible after any such residue row. The checker tries all $2^{10}$ sign words and all eligible dates.

Thus even a completely unique orientation and entrance, obtained without supplying the direction word, allow the two actual tie dodges. The block is a consecutive-prime example away from the global wall. This separates two obstacles. The [rough-pattern construction](../../../research/zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md) allows arbitrary finite parity words when the labels can move between bins. Here the bins are fixed and even the **unique** survivor can be the problematic local word. A proof must exploit a condition beyond uniqueness, such as incompatibility with the earlier wall all the way back to 3.

## Reproduction

**FINITE-EXACT.** Run `python3 -B gilbreath_unique_dodge.py`. The [checker](gilbreath_unique_dodge.py) takes all words and all unlocked sets at lengths 2 through 10. It checks 174,251 pairs of odd histories, the distance minima, all 2,044 sets against direct support enumeration and 166,894 reachable prefix tests with the exterior bits of one reference history fixed per set. It computes the wheel threshold by rational arithmetic.

For each size below, start at index $2^{17}$ of the primes starting at 5, advancing one site until the apex is odd. Test both labels independently through 359. Dates include the apex in $J$, excluded when counting genuine choices.

| Vertices | First prime | Last prime | Unlocked | Smallest possible last change | Minimum set bits |
|---:|---:|---:|---:|---:|---:|
| 4,096 | 1,742,593 | 1,801,433 | 1,004 | 1,021 | 5 |
| 8,192 | 1,742,579 | 1,860,197 | 2,038 | 2,015 | 5 |
| 16,384 | 1,742,579 | 1,979,039 | 4,091 | 3,966 | 5 |
| 32,768 | 1,742,579 | 2,217,181 | 8,145 | 7,167 | 5 |
| 65,536 | 1,742,647 | 2,699,531 | 16,313 | 15,358 | 5 |
| 131,072 | 1,742,647 | 3,681,239 | 32,865 | 28,671 | 5 |

These are prime blocks with odd apex parity, without any assumption of wall failure or an integer survivor. A lower bound proportional to $N$ for the last-change threshold is not asserted.
