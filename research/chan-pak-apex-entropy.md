# Two moving apices and the threshold for the 23 shell

**PROVED.** Let $E$ be a transitive chain of arbitrary length $n$ with two labelled extra vertices. The comparisons between each apex and the chain form a binary word, a 1 for an apex win. Allow either direction between the apices. Let $K_s$ count covers by $s$ ordered directed paths, allowing empty slots, so $K_1=H$. All results below are across **all** widths.

The [one-apex obstruction and synchronized shells](chan-pak-seven-lift-shells.md) concerned
$$
 R=4K_3+10K_2-3H,\qquad M_\pm=4K_3+9K_2\pm H,\qquad S=15K_2-7H.
$$
The third-slot coefficient is costly. Two independent apices still leave $R$ and both flip readings power-sparse, even without any digit constraints. The first synchronized reading at 23, namely $S$, is a genuinely different boundary. A single specified Nim sum **and** a single specified weight already suppress the number of possible $S$ below prime density. These constraints may concern the same or different words and their targets may depend on the width. On prime targets the four-contact bound sharpens this to an obstruction from **either condition alone**.

## Sharp exponents for the number of presentations

For each of the two words independently use either all words ($\lambda=2$) or words with no adjacent ones ($\lambda=\phi=(1+\sqrt5)/2$). A presentation remembers the two rows and the arrow, with the chain in the given order. For $s\ge2$ the number of presentations with $K_s\le X$ is
$$
 \Theta_s\big(X^{\log_{s+2}(\lambda_1\lambda_2)}\big). \tag{1}
$$
The same statement holds restricted to strong $E$, now for **every** $s\ge1$. At $s=1$ unrestricted presentations permit arbitrary padding. The upper bound nevertheless holds for **distinct heights** on all boards. Lower bounds in (1) concern presentations, without injectivity of the integer count.

| Reading | unrestricted exponents | both rows Zeckendorf-legal |
|---|---:|---:|
| ordinary $H$, strong presentations | $\log_3 4>1$ | $\log_3(\phi^2)<1$ |
| $S$, also $7S$ | $1$ | $\log_4(\phi^2)<1$ |
| $R$, also $7R$, and $M_\pm$ | $\log_5 4<1$ | $\log_5(\phi^2)<1$ |

For $s<t$, splitting one slot of a cover into one original path and an additional empty slot embeds $K_s$ into $K_t$. Hence the displayed positive readings with a third-slot term are comparable to $K_3$, and $S$ to $K_2$. Fixed factors and integral quotients by seven do not affect upper exponents. The same conclusions apply to a fixed shell with positive highest nonempty-run coefficient at $s$ and lower ones nonnegative, since when $|E|\ge s$ every cover with fewer than $s$ occupied slots can be cut into $s$ nonempty paths, each result arising from at most a constant depending on $s$ by concatenation and empty-slot placement.

The raw word count suggests the table only if one assumes every vertex really contributes all available choices. The missing argument is control of exceptionally cheap boards at much larger widths. Here the [two-apex ordered-gap transfer](lagrange-chan-pak-two-apex-hankel-and-gilbreath-cut.md) can be turned around. First fix a few sites making gap assignments automatically valid. Then the uncovered positions, which supply fewer gap choices, also carry fewer free digits.

## 1. At least two slots

In each word take the position of the second 1 and the penultimate 0. If both exist in that order, call their open interval the active interval. Otherwise take the empty set. Write $b,a,c$ for the numbers of sites in two, one and zero active intervals, respectively. Put $j=n-b=a+c$. We claim
$$
 K_s\ \ge\ (s+2)^{-4}(s+2)^b(s+1)^a s^c. \tag{2}
$$

Ignore apices without an active interval in the indicated order. Restoring them cannot decrease $K_s$, by inserting each into the first slot by the [insertion lemma of THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). Give each remaining apex its own slot. Choose a winning anchor from its first two wins and a losing anchor from its last two losses. All these anchors can be distinct. Each choice set has size two and any three or more choice sets include the disjoint pair belonging to one apex, so the marriage criterion holds.

Place the losing anchor before its apex and the winning anchor after. The ordinary vertices assigned on each side occur in increasing order. A site before the losing anchor can always go on the first side. A site after the winning anchor can always go on the second. Outside the two anchors at least one option remains, and strictly between them both options are available. These are independent choices since the two anchors protect the terminal comparisons. Each other slot gives at least one option, so every non-anchor site has at least $s$ choices plus one per active interval containing it. All resulting covers are distinct. The four omitted sites cost at most $(s+2)^4$.

At fixed $b,a,c$ the number of presentations is bounded by
$$
 C(j+1)^C (\lambda_1\lambda_2)^b\max(\lambda_1,\lambda_2)^a . \tag{3}
$$
Indeed, when $b>0$ the two left ends are within the first $j+1$ sites and the right ends within the last $j+1$. Outside each active interval there is at most one earlier 1 and one later 0 beyond the endpoints. This costs only polynomially many positions in $j+1$. When $b=0$ all endpoint choices are polynomial in $n+1=j+1$. An inactive word also has only polynomially many possibilities, since it either has at most one 1, or its second 1 has at most one 0 after it. Each freely varying interval of length $m$ has $O(\lambda_i^m)$ assignments. This proves (3).

Let $\alpha=\log_{s+2}(\lambda_1\lambda_2)$. Sum over $b$ first up to its bound from (2). The remaining sum costs at most
$$
 O_s(X^\alpha)\sum_{a,c\ge0}(1+a+c)^C
 \left(\frac{\max(\lambda_1,\lambda_2)}{(s+1)^\alpha}\right)^a s^{-c\alpha}.
$$
It converges. For each indicated choice the exponent ratio $\log(\lambda_1\lambda_2)/\log\max\lambda_i$ is at least $\log_2(2\phi)>\log_2 3$, and $\log(s+2)/\log(s+1)$ decreases for $s\ge1$.

## 2. One slot, where the apex order is forced by the ends

Suppose $E$ is strong and $n\ge4$. Some apex beats site 1 and some apex loses to site $n$. We prove that there is $0\le b\le n$ for which
$$
 H\ge 3^{-4}3^b2^{n-b},
$$
with the number of such presentations bounded by (3) with $a=n-b,c=0$.

If the same apex $A$ has both properties, inspect the other word $B$ on $2,\ldots,n-1$. If its first 1 is at $l$ before its last 0 at $r$, take the $b=r-l-1$ sites strictly between. Use the path order
$$
 (\cdots,n),\quad A,\quad(1,\cdots,r),\quad B,\quad(l,\cdots).
$$
All unset sites may go before $A$. Those below $r$ can also go between the apices, those above $l$ after $B$. Thus the open overlap has three options and other unset sites two. The other word outside the overlap is fixed up to boundary choices, giving (3). If there is no such pair, its interior word is monotone. Take $b=0$, omit $B$ and insert it afterwards. The anchors $1,n$ alone give $2^{n-2}$ paths.

Otherwise name the apex beating 1 by $A$ and the one losing to $n$ by $B$. Let $r$ be the last loss of $A$ (default 0) and $l$ the first win of $B$ (default $n+1$). If $l<r$, necessarily $1<l<r<n$. Use
$$
 (\cdots,r),\quad A,\quad(1,\cdots,n),\quad B,\quad(l,\cdots).
$$
All unset sites can use the middle slot, sites below $r$ the first and sites above $l$ the last. Take $b=r-l-1$. Outside this overlap only one word at each site can be free, giving (3).

If $r<l$, strength forces $B\to A$. Indeed otherwise $A$ and sites through $r$ dominate the rest. Then use $(\cdots,n),B,A,(1,\cdots)$ with two choices for each unset site. If $r=l$ use $(\cdots,n),B,r,A,(1,\cdots)$. In either case $b=0$ and the free portions of the words are disjoint. Summing as before gives the upper bound.

For distinct heights without strength, each nonsingleton strong component contains an apex, so there are at most two. Its chain sites form a contiguous interval, since any intermediate site lies on a directed path between the two extremes. Thus the no-adjacent-ones condition persists. One-apex strong components of length $m$ on the chain have the two extreme anchors, hence at least $2^{m-2}$ paths with $O(\lambda_i^m)$ possibilities. Products of one or two such components contribute at most $O((1+\log X)X^{\log_2\max\lambda_i})$, absorbed by the strict exponent inequality above. Singleton components do not change the count.

## 3. Sharpness and the boundary at 23

Given an ordered slot placement of the two apices, every old vertex in a cover belongs to one of $s+2$ ordered runs of old vertices. Thus
$$
 K_s\le s(s+1)(s+2)^n .
$$
The $s(s+1)$ counts different-slot assignments and the two orders in a common slot. Fix the first word to begin in 10 and end in 0, and the second to begin in 010 and end in 00, leaving all other sites legal in the chosen languages. The first apex and chain are strong, and the second has both an in- and out-neighbor there. These yield $\gg(\lambda_1\lambda_2)^n$ strong presentations. Choose the largest $n$ fitting the upper bound through $X$. This proves the matching lower exponents.

For $S$, even a **single fixed forbidden finite pattern** on one word restores a power saving. For a pattern of length $h\ge1$, disjoint $h$-blocks give growth at most $\lambda=(2^h-1)^{1/h}<2$. Apply (2) and (3) with rates $2,\lambda$ at $s=2$, bounding the contributions by $O((1+\log X)^C X^{\max(\log_4(2\lambda),\log_3 2)})$. This includes constraining only one word to have no neighboring ones.

There is a further loss for unrestricted words when a digit sum is requested. Number sites from 1. For either word, prescribe its Nim sum (the XOR of the occupied indices), its weight (the number of ones), or both. Per prescribed Nim sum pay a factor $(1+\log X)^{-1}$ in the upper bound of (1) for $s\ge2$, and per prescribed weight pay $(1+\log X)^{-1/2}$. Each word may have its own conditions.

Indeed on a consecutive free interval of length $b$ use a block of $D=2^{\lfloor\log_2 b\rfloor}$ consecutive sites. Its low $\log_2 D$ index bits run once over all binary labels. After fixing the exterior, prescribing the full Nim sum entails prescribing those low bits of the block XOR. For weight $v$ the number of subsets with a given low-bit XOR is at most
$$
 D^{-1}\left[\binom Dv+(D-1)[2\mid v]\binom{D/2}{v/2}\right]
 = O(2^D/D^{3/2})
$$
for $D\ge2$, with the second term absent at odd $v$. This follows by character orthogonality, since every nonconstant Walsh character is balanced and has subset generating function $(1-z^2)^{D/2}$. For XOR alone the count is exactly $2^D/D$ and for weight alone the central binomial bound suffices. Apply these estimates to the common overlap independently in each row. For $b\gg\log X$ this gives the factors claimed. The shorter range $b\le\delta\log X$ has a power saving by (2) and (3) for sufficiently small fixed $\delta$, since $\log_{s+1}2<\log_{s+2}4$.

Consequently even with neither word Zeckendorf-constrained, the 23 shell $S$ with **one fixed Nim sum and one fixed weight** has only $O(X/(\log X)^{3/2})$ outputs through $X$. This excludes all-prime coverage by the prime number theorem. The targets may vary with width, with one choice per constraint per width. Allowing target-dependent choices with polynomially many possibilities at one width can undo the saving.


## 4. A single fixed weight or Nim sum already loses the prime frontier

Use the [two-apex four-contact lift](chan-pak-two-apex-four-contact-lift.md) on a common free interval, with arbitrary fixed exterior comparisons. Its estimate is uniform in additive phase twists on the free bits. Let $u$ count the number of rows with prescribed Nim sum and $v$ the number with prescribed weight. Both may range from zero to two. On the two **unrestricted** binary words, retain the indicated exact constraints at each width. Then
$$
 \#\{p\le X:\ p\text{ prime},\ S=p\text{ or }S=7p\text{ for some retained board}\}
 \ \ll\ \frac{X}{(1+\log X)^{1+u+v/2}} . \tag{4}
$$
This also bounds prime or sevenfold-prime targets reached by $7S$, up to the isolated small primes. Thus even one fixed weight **or** one fixed Nim sum blocks almost every prime in both lanes of this family. A bounded union of such schemes has the same conclusion. The proof tolerates $o((\log X)^{u+v/2})$ possible constraint tuples per width, uniformly through the relevant widths, with the corresponding multiplicative loss on the right of (4).

Here are details on the conditioning. Use the decomposition of section 1 for $s=2$, with budget $7X$ for $S$. For some fixed $\delta>0$, the cases $b<\delta\log X$ already contribute $O(X^{1-\eta})$ templates for an $\eta>0$ by section 3. Fix one of the other endpoint configurations and **all bits outside the $b$ sites of joint freedom**. The resulting $2b$ bits can be taken uniform and independent. The active-interval definition puts no further conditions on these bits. For a candidate upper bound we may discard the exact real height bound within each block, retaining only the necessary scale inequality (2).

Write $W$ for the event imposing all designated digit constraints on the block and $\mu$ for its probability. The preceding low-bit argument gives $\mu\ll b^{-u-v/2}$. For squarefree $d$ prime to 210 through level $2^{c b}$,
$$
 \Pr(W,\ d\mid S)=\frac{\mu}{d}+O(2^{-c' b})
$$
for absolute positive $c,c'$. Indeed the Nim indicators are Walsh averages, and each exact weight event can use Fourier inversion modulo $b+1$ after subtracting the fixed exterior weight (impossible requests give zero). Each indicator has an expansion with total absolute coefficient mass one, even when several are multiplied. Inverting divisibility gives the main term from its constant character. A nonconstant character of $S=15K_2-7K_1$ remains nonconstant on the triple of slot counts since $\gcd(15,7)=1$. Apply the cited four-contact bound to the remaining terms with their linear twists.

Shrink the level to $D=2^{c'' b}$ to make the remainder sum exponentially small. The [upper fundamental lemma](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) in dimension one, with $g(\ell)=1/\ell$ at primes $\ell\nmid210$, bounds the block probability of satisfying $W$ and avoiding these primes through $D^{1/s_0}$ by
$$
 O(\mu/b)+O(2^{-\Omega(b)})=O(b^{-1-u-v/2})
$$
for sufficiently large fixed $s_0$. This is the unnormalized sieve, so no division by a potentially tiny $\mu$ is necessary. Since $b=O(\log X)$ we may take $c''$ small enough that the sieve cutoff is below $X^{1/2}$. Every target $p$ or $7p$ with $p>X^{1/2}$ survives. Smaller primes contribute at most $X^{1/2}$ distinct targets. Summing over the bounded-scale blocks by the same convergent series as in (1) proves (4).

The restriction here concerns the **raw inputs** at each width. Prescribing output residues, or calculating an unrestricted input weight after seeing the target, carries a different cost. For $u=v=0$, (4) is only the order of magnitude of the entire prime supply.

## 5. Allow the carry choice to depend on both ends of the target

In (4) one can choose the required weights and Nim sums **after seeing** a positive fraction of the digits of the target. The two ends can use different radices. More precisely fix
$$
 0<\sigma<\tfrac12\log_4(4/3).
$$
For sufficiently small $\theta>0$ depending on $\sigma$, fix $q=7^{k_1}23^{k_2}61^{k_3}\le X^\theta$ with nonnegative exponents. At each width and separately on the $S=p$ and $S=7p$ lanes let the constraint tuple in (4) be an arbitrary function of
$$
 \left(\left\lfloor p/X^{1-\sigma}\right\rfloor,\ p\bmod q\right).
$$
Then (4) still holds, with the constant allowed to depend on $\sigma$. The first coordinate gives a real interval and the second includes, via the [original lift](chan-pak-natural-count-actions.md), the corresponding inverse parameter digits at seven. Thus even a coordinated rule using the two ends together cannot force all prime hits while fixing just one input XOR or weight. There is no restriction on the complexity of the rule.

**Proof.** Write $t=\log_4 X$. The same convergent sum after (3) discards $a+c>\epsilon t$ with a power saving, as its summands beyond this threshold decay geometrically. Also discard $n<(1-\epsilon)t$ by summing $4^n$. Here $\epsilon>0$ is a small constant. By (2) the remaining widths have $n\le(1+\epsilon)t+O(1)$ and $b\ge(1-2\epsilon)t$.

Fix the first and last $L=\lfloor(1/2-2\epsilon)t\rfloor$ sites in both words. This leaves an interval of length $\gg_\epsilon t$ inside the common overlap since $a+c\le\epsilon t$. The endpoint definitions are unaffected by changing these central bits. For any such change the variation in $S$ is at most
$$
 O\big(4^n(3/4)^L+3^n\big).
$$
Indeed there are six ordered slot placements of the two apices for $K_2$, each with four runs. If every run receives a site from each fixed end, all comparisons determining the validity of that assignment are already fixed. At most $8\cdot3^L4^{n-L}$ assignments per placement miss some run at some end. Use $H\le2\cdot3^n$ for the remaining term. Choosing $\epsilon$ sufficiently small makes the displayed variation $o(X^{1-\sigma})$. The real coordinate now permits at most two choices per lane inside any remaining block.

For each lane $S=hp$ with $h=1,7$, split the candidates by $r=p\bmod q$ and test $S\equiv hr\bmod hq$. Use the sieve of section 4 omitting primes dividing $210\cdot23\cdot61$. The combined congruence and divisibility condition is one residue modulo $hqd$. Its constant Fourier term is $\mu/(hqd)$ for the weight and XOR requirement selected by the two target coordinates. Here $\mu\ll t^{-u-v/2}$ since the new free interval still has length $\gg_\epsilon t$. All nonconstant terms satisfy the same exponential bound, by shrinking the positive constants in the sieve level and in $\theta$ to fit the shorter interval. Choose them also small enough that summing the errors over $q$ classes and all sieve divisors retains exponential decay. The main terms summed over $r$ cost at most a constant times the previous bound. The discarded templates were counted without constraints, so no factor $q$ is needed for them. This proves the assertion.

**OPEN.** For unrestricted $S$ the template exponent is exactly one. For the ordinary two-apex count it exceeds one. Neither fact implies a lower bound of this order for distinct integers. The 23 shell and the ordinary count remain different exact-hit problems. Any fixed number of additional exterior vertices with fixed comparisons to each other and to the apices can be ignored for the lower bound on $K_s$ by insertion. This extension assumes only boundedly many choices of their rows on the chain.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_apex_entropy.py` for the [checker](../04-computation/experiments/chan_pak_apex_entropy.py). It exhausts both apex directions and all word pairs through chain length five, checks the slot bounds independently by subset path counting, and verifies the low-bit weight identity on small blocks.
