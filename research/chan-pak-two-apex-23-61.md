# Exact sevenfold companions with two freely moving apices

**CORRECTION of 51bb476ba7 and 434d4365a4.** The [corrected run expansion](chan-pak-spliced-independent-apices.md) adds the binary second row $V$ to $c_1$. The previously reported prime pairs and first collision are withdrawn. Both earlier lower counts become divisible by seven. Section 6 supplies new certified prime examples. Section 8 replaces the trailing-zero inverse. The leading degrees, nine-probe inverse and interval estimates are unchanged.

**PROVED, using a finite terminal certificate.** The independent contacts do break the earlier one-apex shortage of input words. To do this, put both moving rows **outside** a fixed terminal tournament. Each word has an exact sevenfold companion of the same order. Moreover the number of successive factors seven may grow proportionally to the logarithm of the target. The integer at the bottom of the sequence can be located on a prescribed side of any large target, in a prescribed class modulo powers of 7, 23 and 61, with all its prime factors large.

**OPEN.** The proof leaves an interval with many possible integer lifts. It neither proves every prescribed prime is hit nor proves that infinitely many bottom counts are prime.

## 1. The two directions of substitution

For a tournament $D$ write $K_j(D)$ for ordered covers by $j$ directed paths allowing empty slots, so $K_1=H$ is the ordinary Hamilton path count. The [earlier sevenfold shells](chan-pak-seven-lift-shells.md) give $S=15K_2-7H$ and $R=4K_3+10K_2-3H$ together with their exact septuples. Giving their **inner** tournament two moving apices still leaves $R$ sparse. Even unrestricted contacts give at most $O(X^{\log_5 4})$ distinct $R\le X$. The count of presentations at $S$ is critical, and fixing even one input Nim sum or weight loses almost all prime targets. See the [entropy and prime bounds](chan-pak-apex-entropy.md).

Reverse the roles. Use a chain of $n$ vertices with contacts $u,v$ to the two apices $a\to b$, and all comparisons forward from the chain to a terminal $D$, and from $D$ to both apices. Let $w_i=2u_i+v_i$, where 1 in either row means an apex win. The [order-275 terminal certificate](chan-pak-spliced-independent-apices.md) gives $B,C$ with
$$
 K_j(C)=7K_j(B)\quad(1\le j\le3),\quad
 \gcd(K_1(B),K_2(B),K_3(B))=1,\quad
 \gcd(K_1(B),30\cdot7\cdot23\cdot61)=1 .
$$
The first three coordinates suffice because a run in $D$ must end at an apex or the end. Write $A_j=K_j(B)$ and $c_1,c_2,c_3$ for the three word coefficients in that certificate. With $t$ terminal blocks, oriented forward between successive blocks, set
$$
 L_t(w)=c_1(w) A_1^t+c_2(w) A_2^t+c_3(w) A_3^t.
$$
Replacing $i$ of the $t$ copies of $B$ by $C$ gives exactly $7^i L_t(w)$ for every word, since the slots multiply on ordered joins. No choice of digits or assumption of primality enters this identity.

The [joint coefficient theorem](chan-pak-independent-splice-coordinates.md) proves the following precise separation. At the first $12t,5t,2t$ digits respectively in bases $7,23,61$, only the quartic coefficient $c_1$ contributes to $L_t$. The next independent coordinate is $c_2$ at 7 and 23 but $c_3$ at 61. Unrestricted input words have four choices per site on a height scale of three. The same construction with two Zeckendorf rows has only $\phi^2<3$ choices per site asymptotically. Section 7 proves sparsity for both legal rows across all widths and all ladder lengths, even without a prescribed prefix.

There is a different $23,61$ effect even without terminals. At half-width $k=20+660m$ the [maximal ordinary counts](chan-pak-two-apex-ternary.md) at widths $2k,2k+1$ both vanish modulo 23, and the even maximum vanishes modulo 61. They cannot both pass the next 23-digit test. The exact congruences for the extrema and the valuations of the terminal triple concern different objects.

## 2. Quantitative placement

Let
$$
 \alpha=1-\tfrac12\log_3(3/2)=0.81546\ldots .
$$
Fix $0<\epsilon<1-\alpha$. There are constants $\delta,\eta>0$ such that, for every sufficiently large $X$, either requested side of $X$, every $1\le t\le\delta\log X$, every $q=7^a23^b61^c\le X^\delta$ with nonnegative exponents, and every unit $p\bmod q$, there exists a word with

* $0<|L_t-X|<X^{\alpha+\epsilon}$ on the requested side,
* $L_t\equiv p\bmod q$,
* all prime divisors of $L_t$ greater than $X^\eta$.

Every $7^i L_t$ for $0\le i\le t$ occurs on a **strong** tournament of the same order $O(\log X)$ and has exactly $i$ factors seven. Both full rows may have no adjacent ones. On a designated common middle of length $\gg_\epsilon\log X$ each row may simultaneously be required to have its own central weight and its own prescribed Nim sum of local occupied labels. The weight and Nim sum here apply only to that middle. The proof also applies to unrestricted rows.

By shrinking $\delta$ one can require $\gg X^\delta$ distinct bottom values for the same target and congruence. Indeed apply the result first with a larger digit budget, and extend the requested unit class by a further power of 23 of size $\asymp X^\delta$. Distinct lifts give distinct integers. This lower bound uses no independence heuristic about collisions.

## 3. Locating a free interval using leading and trailing contacts

For a uniformly random assignment of each chain site to one of three gaps let $I,J$ read the two apex wins on the first sites of gaps 1 and 2, with empty giving zero. If the last $l$ letters are 00, except with probability $O((2/3)^l)$ every gap receives at least one of those sites. On this event both last-site wins are zero and no gap is empty. The [three-coefficient formula](chan-pak-spliced-independent-apices.md) leaves just $IJ$ in $c_3$. Since $A_1,A_2\le A_3$, and the two apex orders give the same expectation of $IJ$ by swapping the gap labels,
$$
 \frac{L_t}{2 A_3^t 3^n}=\mathbb E[IJ]+O((2/3)^l). \tag{1}
$$
Similarly the first $l$ sites determine this expectation to error $O((2/3)^l)$. The constants are independent of $t$. In (1) the letters 00 mean two zero bits at each site.

On an infinite input prescribe $v=1010\ldots$ and let $u$ vary. Then
$$
 \mathbb E[IJ]=\sum_{i\ge1}d_i u_i,\qquad
 d_i=\tfrac13(2/3)^{i-1} b_i,\qquad
 |b_i-2/3|\le 2^{-(i-1)} .
$$
Indeed conditional on the first gap-1 site being $i$, the preceding sites independently fall into gaps 0 and 2 with equal probabilities. In the infinite fair process the first gap-2 position is odd with probability $2/3$. Only absence through $i-1$ can change the answer.

For $i\ge7$, let $J_i=d_i+d_{i+2}+\cdots$. The bounds on $b_i$ give $J_{i+1}\ge d_i$ since $(2/3)/(1-(2/3)^2)=6/5$ and $(6/5)(2/3-1/64)>2/3+1/64$. They also give $d_i>d_{i+1}$, hence $J_i\ge J_{i+1}$. All of $[0,J_i]$ is attained by legal tails. The two subintervals from prefixing 0 and 10 are $[0,J_{i+1}]$ and $[d_i,d_i+J_{i+2}]$. They cover the desired interval, and the residual intervals tend to zero. Set the first six $u$ bits to zero.

Take $Y=X\pm X^{\alpha+\epsilon}/2$. Choose the least positive $n$ with $Y/(2 A_3^t 3^n)\le J_7$. Take $\delta$ small enough that $A_3^t\le X^{\epsilon/2}$. Thus $3^n\asymp X/A_3^t$. Choose an infinite expansion at the displayed ratio. For $l=\lfloor(1-\epsilon/2)n/2\rfloor$ copy its first $l$ columns and impose $l$ trailing zero columns. The intervening region is free subject to boundary guards. In particular every such word has
$$
 |L_t-Y|\ll X(2/3)^l\ll X^{1-(1-\alpha)(1-\epsilon/2)^2}=o(X^{\alpha+\epsilon}).
$$
All boards are strong. The second apex beats the first chain site, which reaches the chain and every terminal vertex. These reach both apices, and the first apex beats the second.

## 4. Removing every fixed bad prime by a bounded correction

Let $D$ now denote the squarefree product of primes dividing $30 A_1$. It is coprime to $7\cdot23\cdot61$. We prove a fixed positive proportion of the middle choices give $\gcd(L_t,D)=1$, uniformly in the frozen ends, weights on the designated subinterval and $t$.

Use the gap transfer from the splice proof. For each apex order record $X$ (the last win in gap 0), $I,Y,E$ (first win, last win and emptiness of gap 1), and $J,F$ (first win and emptiness of gap 2). Empty wins are zero. A basis for the functions on the $2\cdot5\cdot3$ states is the product of
$$
 (1,X),\qquad (1,E,I,Y,IY),\qquad (1,F,J).
$$
The basis changes are invertible over the integers, by evaluation on the empty and nonempty states. Appending a letter with ordered bits $u,v$ sums three substitution operators, one for each gap. The first sets $X=u$. The second sets $I'=I+uE$, $Y'=v$, $E'=0$. The third sets $J'=J+vF$, $F'=0$. Each acts triangularly on this basis with diagonal independent of the letter. For example $(IY)'=v(I+uE)$. The sum has a common diagonal with entries in $\{0,1,2,3\}$. Use the direct sum over both orders.

Modulo $D$ some positive power of the zero-letter transfer is idempotent, by eventual periodicity. Denote it by $P$ and write $M_w$ for the transfer of a word. At each prime dividing $D$, $P$ projects onto the stable image of the zero transfer. The restriction of $P M_w P$ to this image is invertible. Indeed on the triangular coordinate flag the image has one graded dimension precisely at each nonzero diagonal entry of the zero transfer. There the induced map acts by that entry raised to $|w|$. Equivalently the image is spanned by $P e_i$ at the unit diagonal positions, triangular with leading coefficient one. This proves invertibility without inverting 2 or 3 at their own primes.

The sandwiched products therefore form a finite group with identity $P$ under composition, by CRT and closure under multiplication. In particular every $P M_w P$ has an inverse $P M_v P$ represented by a uniformly bounded word $v$. For legal rows use just the semigroup generated by the sandwiched legal words. They are closed under multiplication because the intervening zero guards preserve legality. Finiteness and invertibility again give all inverses in this semigroup.

Prepending zero letters creates universal sources and has no effect on the path count. Consequently after **any** chosen prefix $w$ one may append a realization of $P M_v P$ and any number of trailing zeroes, leaving the count modulo $D$ equal to that of an all-zero word. To see this on matrices, prepend $P$ for free and multiply $P M_w P M_v P=P$. The all-zero count is $A_1^t$, a unit. Pad with zeros to a common correction length. This length is independent of $X$, though the group argument gives no small practical value.

Within the free region reserve this fixed length for the correction, leaving zero guards and a common interval of length $N=2^j-1\gg_\epsilon\log X$ for the two word choices. Any extra sites can be fixed to zero. Impose the requested central weights and local Nim sums just on those $N$ sites. For each such pair of rows at least one allowed correction succeeds. One may average uniformly over all correction strings of the fixed length separated by zero guards, since there are only constantly many. The resulting success probability is bounded below independently of the width.

## 5. The sieve and its exact limitation

Condition on the designated weights and Nim sums. For each fixed correction the degree-four part of $L_t$ on the middle is $A_1^t$ times the corresponding part of the ordinary two-apex count. Thus at any modulus $m$ coprime to $D$ up to $2^{cN}$, the [four-contact estimate](chan-pak-two-apex-four-contact-lift.md) gives
$$
 \Pr[L_t=r\bmod m,\ \gcd(L_t,D)=1]
 =\frac{\Pr[\gcd(L_t,D)=1]}m+O(2^{-c'N}).
$$
Expand the fixed bad-prime test into characters modulo $D$ to obtain the extra degree-four twist in that estimate. Linear bit twists from the digital constraints cost only the polynomial conditioning factor. Average over corrections, **before** dividing by the probability of the bad-prime test.

Prescribe $p\bmod q$ and take $m=qd$ for squarefree $d$ coprime to $D\cdot7\cdot23\cdot61$. If any of $7,23,61$ is absent from $q$, enlarge $q$ to include it and extend by an arbitrary unit class there. The digit budget absorbs this fixed factor. The proportion in the prescribed class surviving the bad-prime test is $\gg 1/q$, and within that sample the density of $d\mid L_t$ is
$$1/d+O(q\,2^{-c'N}).$$
Taking $\delta$ small, these errors sum to exponentially little through level $2^{c''N}$ for some $c''>0$. The [fundamental lemma of the combinatorial sieve](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) in dimension one, as in the [carry sieve](chan-pak-carry-sieve.md), gives a surviving proportion $\gg1/N$ up to $2^{c''N/s}$ for sufficiently large fixed $s$. This prime cutoff exceeds $X^\eta$ for some fixed positive $\eta$. This proves section 2.

For example, take $X$ to be a large prime and the target class to be $X\bmod q$. We obtain genuine ordinary counts $X+jq$ and $7(X+jq)$ on both sides with $0<|j|<X^{\alpha+\epsilon}/q$. Since these are odd one can use $2q$ as the step. The proof selects nonzero errors. To reach the actual prime one needs a new argument fixing the integer quotient. In particular $4^n$ presentations for values on the scale $3^n$ leave room for an interval theorem but do not establish one. The [two largest ordinary counts](chan-pak-two-apex-ternary.md) already show how uneven that map can be at a fixed width.

## 6. Two exact prime pairs

**Correction to sections 6 and 8.** Removing an extraneous $-eEJ$
in the [terminal transfer](chan-pak-spliced-independent-apices.md)
adds $V$ times the first terminal coordinate to the previous reading,
where $V$ is the binary value of the second row. Both former addresses
give terminal counts divisible by seven. The table below replaces
both, preserving the widths, weights, Nim sums, legality and digit
lengths. The checker retains the two original words as negative
controls. Section 8 replaces the input probes of the bounded-width
inverse. The nine-probe proof and the 7, 23, 61 valuations are unchanged.

**FINITE-EXACT.** Here are two fully specified addresses, encoded by $2u_i+v_i$. In each case the base host without the terminal has prime count $H$, the terminal $B$ gives a prime $p$, and $C$ gives exactly $7p$. The numeral is the contact word, not a base-four representation of the count.

| Width | Contact word | Weight of each row | Nim sum of each row | $H$ | Digits of $p$ |
|---:|---|---:|---:|---:|---:|
| 23 | `20300021010000030101202` | 6 | 23 | 7966397381 | 170 |
| 61 | `2100201200000002000200210030010012121010303010030021212100020` | 16 | 61 | 25397541605748367500259313797 | 188 |

Both rows have no adjacent ones. In both examples $p\equiv1\bmod7$. The $p,7p$ boards are strong and have orders 300 and 338 respectively. The [exact checker](../04-computation/experiments/chan_pak_two_apex_23_61.py) evaluates the ordered transfer, computes the two terminal products by subset recursion, and uses PARI/GP to generate and verify primality certificates for $H$ and $p$. Run `python3 -B 04-computation/experiments/chan_pak_two_apex_23_61.py` to print the full integers. The checker also tests the assignment counts through width four and the cubic and quadratic formulas for the [joint coefficient theorem](chan-pak-independent-splice-coordinates.md) through width nine.

The certified bottom counts in width order are
```text
13453993395062762773591834761627305133070152208651887383044550572017195577674432009180932233484942058975056032352897123132746091469642382369455565639286245876705623521629
27960414908266875776757811421006624587778369803205160396479300921531794918871970909527754497426261639617008324228790825778736256501163759206754278439872321340306361581031781949336367973367
```

## 7. How many rows need to be unrestricted?

**PROVED.** Allow any width, any $t\ge1$ and any $0\le i\le t$. Delete the initial zero letters, which only add sources. Count reduced presentations $(w,t,i)$ of $7^i L_t\le X$, with each row independently unrestricted ($\lambda=2$) or Zeckendorf-legal ($\lambda=\phi$). Their number is
$$
 \Theta\big(X^\beta\big),\qquad \beta=\log_3(\lambda_1\lambda_2).
$$
The lower bound holds even for strong tournaments. The upper bound hence holds for distinct counts, without any hypothesis of bounded multiplicity. With two legal rows $\beta=0.87603\ldots$, so even the union over all these ladders misses almost all primes and almost all septuples of primes. A binary row and a legal row give $\beta=1.06894\ldots$, already above one. Exact coverage in this mixed case remains open.

For the upper bound work first with $t=1,i=0$. This is the first-contact version of the [gap argument](chan-pak-apex-entropy.md). After reduction suppose the first column is nonzero. Let $j>1$ be the first site at which one can choose **different** rows winning at sites $1,j$ respectively. Order the apices accordingly. Assign 1 to gap 1 and $j$ to gap 2. Each of the $j-2$ intervening sites has two choices of gap, 0 or 1. Each of the $n-j$ remaining sites has three. Put a nonempty terminal run in each gap. Its first vertex follows a chain site, or starts the path in the case of empty gap 0, and its last vertex beats both apices. Thus, with $a=j-2,\ b=n-j$,
$$
 W_B\ge Q_3(B)2^a3^b .
$$
The intervening sites have at most one available row, whichever won at 1, and none if both won. There are $O(\lambda_*^a(\lambda_1\lambda_2)^b)$ words for these parameters, $\lambda_*=\max(\lambda_1,\lambda_2)$. Since $\lambda_*<2^\beta$ for all three language pairs, summing first over $b$ then $a$ gives $O(X^\beta)$. If there is no $j$, put 1 in gap 1 and leave gap 2 empty. Use runs in gaps 0 and 1, giving $W_B\ge Q_2(B)2^{n-1}$ with $O(\lambda_*^{n-1})$ words. The empty reduced word adds one possibility.

For general $t$, each path with a terminal $B$ extends in at least $A_1^{t-1}$ ways. Insert Hamilton paths of the extra blocks in order at the end of the last terminal run, preserving its exit. Restriction recovers the original path. Summing the upper bound over $t,i$ therefore costs only the convergent factor
$$\sum_{t\ge1}A_1^{-\beta(t-1)}\sum_{i=0}^t7^{-i\beta}.$$
Conversely use $t=1,i=0$, prefix 30 and arbitrary legal or unrestricted tails as appropriate. All such boards are strong and $W_B\le C3^n$ for a fixed $C$. Choose $n=\lfloor\log_3(X/C)\rfloor$. This gives the matching number of presentations.

This separates two issues in the original prediction. The fourth letter is useful even if only one row gains full freedom. But the distinct-value count, and especially its restriction to a single prescribed integer, needs a multiplicity or an inverse theorem beyond this estimate.

## 8. Recovering both rows from three ordinary counts

**PROVED after correction.** At known width $n\le65t-4$, these
three ordinary counts determine the two rows exactly:
$$
              L_t(w),\qquad L_t(10w),\qquad L_t(20w).
$$
The prefixes are two separate letters each. All probes preserve
no-adjacent-ones legality and have sevenfold companions. The same
$t$ works for every word at that width, with $t=1$ through **61**.
One may also include a fixed leading 30 in $w$ for strong boards,
counting it toward $n$.

The previous formula $V=c_1(w)-c_1(w0)$ is **retracted**. The
right side vanishes even on the word 1, whose second row has value
one. The corrected zero continuation is
$$
 c_1(w0^r)=c_1(w),\quad c_2(w0^r)=2^r c_2(w),\quad
 c_3(w0^r)=3^r c_3(w). \tag{3}
$$
Indeed each zero placed in gap 0, 1 or 2 kills respectively $X$,
both $Y,E$, or $F$, leaving $I,J$ unchanged. Now every monomial
in $c_1$ must avoid two gaps, every one in $c_2$ avoids one, and
$IJ$ allows all three. Exchanging the rows still gives
$c_2(w^*)-c_2(w)=U-V$ from $eEJ$, where $U,V$ are the two binary
integers. We make no injectivity claim for the old triple.

For a probe of length $m\le n+2$, the corrected assignment formula
gives $|c_1|\le12\cdot3^m$ and $|c_2|\le4\cdot3^m$. Indeed $IJ$,
$EJ$ and $IF$ are mutually exclusive and there are two orders.
The certificate gives $A_3>3^{65}A_2$ and $A_2>3^{86}A_1$, so
$$
 \left|L_t/A_3^t-c_3\right|
 <(4+12\cdot3^{-86t})3^{m-65t}<1/2 .
$$
Round to obtain $c_3$. Subtract $c_3 A_3^t$, divide by $A_2^t$
and round again since $12\cdot3^{m-86t}<1/2$. The remaining
multiple of $A_1^t$ yields $c_1$.

The free sites are shifted together in the quadratic sum for $c_3$,
so their mutual contribution is unchanged. The leading 1 or 2 adds
one set of cross terms:
$$
 c_3(10w)-c_3(w)=4F(u),\quad
 c_3(20w)-c_3(w)=4F(v),\quad
 F(x)=\sum_{i=1}^n 2^{i-1}3^{n-i}x_i.                         \tag{2}
$$
The first bit is the parity of $F(x)$. Subtract it times $3^{n-1}$
and halve to recover the shorter address recursively. This recovers
both rows, including their Nim sums and legality.

**FINITE-EXACT.** The first single-triple collision occurs at width
two, with $c(01)=c(20)=(1,2,0)$. All four width-one triples are
different. Appending any number of zeros preserves this collision.
The formerly cited pair 023120 and 200130 has first coordinates
$-15$ and $-21$ respectively. The
[checker](../04-computation/experiments/chan_pak_two_apex_23_61.py)
tests the repaired decoder through width six and on the two prime
examples.

The three readings give an exact membership test for a prescribed **triple**. Decode, check that $U,V$ are $n$-bit integers and recompute all three readings. For one prescribed prime the other two readings are unknown. Obtaining their existence uniformly at the much larger widths where the number of presentations can match prime density is still open. In fact the rounding regime itself is sparse, since $L_t\ge A_1^t$ by placing a terminal run first after the entire chain, then $a,b$ in that order. Up to $X$ there are $O(X^{65\log 4/\log A_1})$ inputs in this regime by summing $4^{65t}$ over $t\le\log X/\log A_1$, with exponent below one. The inverse identifies precisely what the two extra readings buy and why mere digit recovery cannot complete Chan–Pak.

### A fixed terminal also works at every width with nine local probes

There is a second inverse with **no rounding** and no extra terminal blocks. Fix any $t\ge1$. For $b=0,1,2$ form the prefixed word $z_b=30b0\,w$ (four individual letters before $w$). Read $L_t(z_b0^r)$ for $r=0,1,2$. All nine boards are strong. For a legal word both rows remain legal in each probe. Equation (3) gives
$$
 R_b=\frac{L_t(z_b00)-3L_t(z_b0)+2L_t(z_b)}{2A_3^t}=c_3(z_b).
$$
This kills the constant and doubling terms. In the explicit quadratic formula the new site at position 3 pairs with position 1 and with the original sites at $4+i$. Consequently
$$
 \frac{R_1-R_0}{4}-3^{n+1}=F(u),\qquad
 \frac{R_2-R_0}{4}-3^{n+1}=F(v),\qquad
 F(x)=\sum_{i=1}^n 2^{i-1}3^{n-i}x_i .
$$
For two distinct words the exact 2-adic valuation of the difference of their $F$ values is the **first** differing index minus one. Its 3-adic valuation is $n$ minus the **last** differing index. In each case a unique term has minimum valuation. Thus $F$ modulo $2^a$ determines the first $a$ letters and $F$ modulo $3^b$ the last $b$ letters for $a,b\le n$. One recovers the full word whenever $a+b\ge n$. This gives a two-ended digit test on actual counts at a cost of at most six extra chain sites. All growth and sparsity bounds of section 7 still apply at fixed $t$. Even here it is the joint vector that is invertible.
