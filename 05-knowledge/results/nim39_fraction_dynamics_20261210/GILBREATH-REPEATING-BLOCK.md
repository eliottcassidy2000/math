# A logarithmic spike defeats robust height tests and early gcd tests together

**PROVED for synthetic tapes.** The [robust prime height conclusion](GILBREATH-ROBUST.md) and a growing range of primitive cuts, even together with the correct mean scale and a growing small-prime sieve, do not force a binary endpoint. This separates two potential inputs to the [positive chain argument](GILBREATH-CHAINS.md) from an independent test on the prime gap bits.

For arbitrarily large $N$ put $L=\log N$, $U=\log_2 L$, $\gamma=10^{-5}$, $\alpha=10^{-6}$,
$$
 P=2^{\lfloor\gamma U\rfloor},\qquad T=\lfloor P/U\rfloor.
$$
There exist positive integer half-gap words of length $N$ with all the following properties.

* They start $1,1,2$. Their maximum is $O(L)$ and their sum is $(1+o(1))NL/2$. The odd labels obtained by starting at 3 and adding twice each entry begin $3,5,7,11$. Every subsequent label is coprime to all odd primes through $\lfloor\sqrt U\rfloor$.
* On **every** subword of length at least $2P$, the first $T$ positive depths each contain an actual 1, and the top has gcd one.
* On **every** such subword, allowing the free gap changes and up to an $\alpha$ fraction of charged gap edits from the robust theorem, its two-alternative conclusion holds at **all** depths $d\le1.01U$ and all permitted $R$. This includes arbitrary replacement magnitudes. Only the gap-edit part of the test is imposed, with no requirement of actual primality.
* The final height at depth $N-1$ is at least three.

The example need not be safe at all earlier depths. In particular this is a counterexample to an implication about endpoint height, without a first-failure hypothesis. In contrast to the [Thue–Morse cascade](GILBREATH-CASCADE.md), the present construction **fails** the [unconditional prime mismatch test](GILBREATH-LOG-MISMATCH.md). The entire input differs from a $P$-periodic word at just five or fewer sites. This is a useful reason to retain that test alongside ordinary-height information.

## Construction

Let $W$ be the product of odd primes through $\lfloor\sqrt U\rfloor$, so $\log W=o(U)$ even by the factorial bound. Put $B_0=\lfloor L/(P U^2)\rfloor$ and let $c$ be the nearest multiple of $W$ to $L/2$. After the three initial gaps put one bridge gap within $W$ of $c$ so that the next label is $-1\bmod W$. Reserve the last gap for a terminal spike. In between, repeat a period of $P$ half-gaps, truncating it at the end.

The first $T+2$ entries in each period are $T$ copies of $c$, then $c+1,c-1$. Each remaining slot is sampled independently once from the multiples of $W$ in $[c,c+B_0]$. The labels cycle between residues $-1$ and $1$ modulo $W$. Every width-$2P$ subword contains this complete marked pattern for large $N$, since missing a pattern at either end costs at most $P+T+2$ sites in the periodic part together, and at most five sites lie outside it. At every depth $1\le t\le T$, use the $t$ copies of $c$ followed by $c+1$. Their apex is 1. This also gives the top gcd.

### Why the unknown edits still fail to produce a strip

Fix $d,R$ and $k=\lceil R^2\log^2(2+U)\rceil$, $s=k+d$ as in the robust theorem. On a short input segment contained entirely in the independent part of one period, consider **any** local alignment with $\le\gamma k$ charged operations producing $s$ letters. Use $I$ for the retained unsubstituted sites among its first $k$ new letters. There are at least $(1-\gamma)k$ of them and the modified values there are $\le\lceil L^{1+2\alpha}\rceil$.

By [the projection bound (1)](GILBREATH-ROBUST.md), violation of the two alternatives allows at most $2^{(1-0.00004)kU}$ assignments on $I$. Undoing free edits costs at most $(\alpha+o(1))kU$ bits. At those positions the original choices are independent, each uniform on a set of size $2^{(1-\gamma-o(1))U}$. Thus the probability of any such violation for fixed start and alignment is at most
$$
  2^{(1-0.00004+\alpha-(1-\gamma)^2+o(1))kU}.
$$
The exponent coefficient is strictly negative. All alignments and choices of original length cost $O(k)$ bits, all phases and parameters $O(U)$ more. Here $k+d=o(T)$ even for the largest allowed $R$. A union bound gives one period good for all these tests. No independence across repeats is used.

For any long subword and global alignment, charge deletions to the next consumed output site, as in the robust proof. Starts with local charge above $\gamma k$ cost at most $(0.1+o(1))$ times the original length. Among the others an original segment has length at most $s+\gamma k$. To hit the deterministic pattern or a word end, the starting cursor must lie in a union of intervals of length $O(T+s)$ per period or end. The number of cursor positions there is $o(1)$ times the original length, uniformly even on a width-$2P$ subword. Repeated cursors add at most the total number of insertions. This leaves at least $0.8$ times the new length of good starts. The estimate also covers subwords containing the bridge or the spike.

### Why the terminal spike is cheap

For a cyclic word $a$ of dyadic period $P$, reduction modulo two gives
$$
              D^P a\equiv(1+S)^P a=(1+S^P)a=0\pmod2 .
$$
After dividing by two the same argument applies again, by homogeneity of $D$. The first difference of the periodic bulk is bounded by $B_0+2$, so the entire bulk is identically zero from depth
$$
               J=1+P\lceil\log_2(B_0+3)\rceil
$$
onward wherever supported. Divisibility by a power of two greater than the cap forces this conclusion.

Remove the spike temporarily and let $y_t$ be the rightmost height in the remaining word at depth $t$, $0\le t\le N-2$. At most four terminal cones touch the four exceptional initial gaps. Their readings and $y_0$ are $O(L)$ each. Other nonzero readings occur only before depth $J$ and are at most $B_0+2$. Thus
$$
                \sum_t y_t=O(L)+O(J(B_0+2))=O(L).
$$
Take the smallest multiple of $W$ at least $3+\sum_t y_t$ as final gap. It preserves the wheel. The right endpoint now beats every successive driver by strict subtraction, finishing in $[3,3+W)$. This proves all the assertions.

**Remaining question.** Can the structured sparse parity exceptions in the chain test be excluded on primes by a generalization of the fixed-shift mismatch theorem to changing Pascal intervals? An ordinary repeat is detected immediately in this example. The cascade shows why a more general test is needed.

