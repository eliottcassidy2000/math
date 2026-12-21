# Physical gate reads for the fair Gilbreath spike: sharp cap-three and cap-four budgets

Use [Hardy's fair-gate boundary model](https://github.com/eliottcassidy2000/math/blob/f5b35899d7f3a26f4339a9e223b853350893298d/research/hardy-gilbreath-fair-boundary-read-budget.md), a single boundary spike and binary background. Let $T=2^h$, $b$ be the left Newton column of the physical gate tape, and choose a binary-tail Newton column $a$ after making some physical gate reads. A charge budget $K=M-2$ accepts exactly when
\[
 \sum_j(a_j+2(1-a_j)b_j)\le K.
\]
The physical gate bits are independent fair bits, hence $b$ is uniform on $\mathbb F_2^T$. The tape is a mathematical lane model, not a distribution of consecutive prime gaps.

**At cap 3** ($K=1$), $q$ physical gate reads give the exact optimum
\[
2^{-T}\bigl(1+\min(T,2^q)\bigr).
\]
In particular $h$ physical reads match full lookahead. **At cap 4** ($K=2$) and $h\ge2$, exactly $2h-1$ adaptive physical gate reads match full lookahead, with success probability $2^{-T}(1+T+\binom T2)$. A direct protocol uses no overall parity read.

## What a physical gate can test

Over $\mathbb F_2$, the triangular Pascal transform is its own inverse: the $(i,j)$ coefficient of its square is $\binom{i}{j}2^{i-j}$, which is zero unless $i=j$. So physical gate $g_i=\sum_{j\subseteq i}b_j$ by Lucas, with indices as $h$-bit masks. Give each Newton location $j$ its complemented label $u\in\mathbb F_2^h$. For any set $S$ of bit positions, the physical gate whose mask has zeros exactly in $S$ reports
\[
 \sum_{u\in\operatorname{supp}b}\prod_{\ell\in S} u_\ell.
\]
Thus a read can ask a first moment or a pairwise moment of the complemented labels, without explicitly transforming the full tape. The empty moment would be the support parity, but it is not needed in either protocol.

## Cap 3: each report leaf names one possible charge

For a chosen tail, at most one one-charge support is accepted, and the zero support can be accepted with it by putting a single tail one there. No support of size two or more can survive. Any depth-$q$ decision tree therefore accepts at most $\min(T,2^q)$ one-charge inputs. For $q\le h$, read $q$ different first moments. Every binary answer occurs on some one-charge label, and a representative of each class can be assigned to its decision leaf. The all-zero support also passes because the tail contains only one one. At $q=h$ all one-charge inputs are recovered. This differs sharply from named Newton reads, which at cap 3 separate only the queried one-charge locations and one unqueried class.

## Cap 4: an anchor bit recovers every eligible pair

Any two-charge support $\{u,v\}$ must be matched exactly by the chosen tail, since any missing charge already spends two units and the other charge spends at least one. Hence different two-charge inputs need different decision leaves. This requires $\lceil\log_2\binom{2^h}{2}\rceil=2h-1$ reads for $h\ge2$.

For the matching upper bound, read all $h$ first moments, giving a vector $d$. With two charges it equals $u+v$, with one charge it is that charge's label, and with no charge it is zero. If $d=0$, accept the zero support and the singleton at label zero by placing just the latter tail one; there cannot be two distinct labels summing to zero.

If $d\ne0$, choose a coordinate $i$ with $d_i=1$. Read the $h-1$ moments for $S=\{i,j\}$, $j\ne i$. In a pair, name the label with $i$th bit one as $u$. Each read is then exactly $u_j$, so the pair is $\{u,u+d\}$. If the input was a singleton labeled $d$, the same reads are $d_j$ and the recovered pair is $\{d,0\}$, which contains the actual singleton. Output that pair as the tail support, whether the input was a pair or a singleton. It spends two units and therefore survives in both cases. The zero-support branch needed only the first $h$ reads. Every support of size at most two survives, attaining full lookahead with the lower-bound number of reads.

This is an exact distinction between physical and transformed addresses. The gain comes from recovering labels through first and second Boolean moments, not from assuming the prime-derived Newton charges are independent.

## Higher caps: physical moment restrictions force polynomial read depth

For $K=2^d-1$ with fixed $d\ge1$ and $h$ large, let $Q_d(h)$ be the minimum worst-case number of adaptive physical reads that matches full lookahead. Then
\[
 \binom hd\le Q_d(h)\le \sum_{i=1}^d\binom hi.
\]
Thus the leading asymptotic is $\binom hd$ even with feedback. In particular **cap 5** ($K=3$) needs $\binom h2+O(h)$ physical reads. This is already quadratic in $h$ despite the number of possible charge supports requiring only $O(h)$ unconstrained bits.

**Lower bound.** Work on the transcript of the singleton at complemented label zero. For each $d$-element set $S$ of label coordinates, compare the support consisting of all $2^d-1$ nonzero labels in the coordinate subcube on $S$. Its reported moments agree with that singleton on every physical read except the monomial on exactly $S$: a proper nonempty monomial inside $S$ has an even number of ones, a monomial involving another bit is zero, and both supports have odd parity. To survive a support of size exactly $K$, the tail must equal it. That tail does not contain label zero, so its cost on the test singleton is $K+2$. An algorithm with full lookahead success must accept both inputs, and hence must read the monomial on $S$ along the singleton transcript. This holds separately for every $S$ and does not assume nonadaptive queries.

**Upper bound.** Read all nonempty moments of degree at most $d$. A nonzero Boolean table whose moments all vanish through degree $d$, including the empty moment, has support at least $2^{d+1}$. For a short proof split by the last coordinate into tables $f_0,f_1$. Each annihilates degree through $d-1$ (use monomials with the last coordinate for $f_1$, and add the two halves for $f_0$). Their sum annihilates through degree $d$. If their sum is nonzero, its smaller-cube support lower bound also bounds the total support; if they are equal and nonzero, induction doubles the degree-$(d-1)$ lower bound. The base at degree zero is even nonzero weight, and when the degree reaches the cube dimension all moments determine the table.

If two supports of size at most $K$ give the same nonempty reads, their symmetric difference has weight at most $2K=2^{d+1}-2$. Add the singleton at zero if necessary to kill its empty moment, changing none of the others. The resulting weight is still below $2^{d+1}$, so the two alternatives can differ only at zero. Output the larger compatible support; if there is no compatible support the input could not survive even with full lookahead. On a compatible input this tail contains it and spends at most $K$. Thus the empty moment is not needed.

## One charge beyond a Mersenne cap: adaptivity still saves an entire degree

Let $K=2^d$ with fixed $d\ge2$. The same leading adaptive budget holds:
\[
 Q(h,K)=\binom hd+O_d(h^{d-1}).
\]
In particular **cap 6**, like cap 5, has quadratic adaptive read complexity, even though [the exact fixed bank](https://github.com/eliottcassidy2000/math/blob/8493e19b204dff67cab913f40c92531df263e800/research/littlewood-gilbreath-exact-fixed-physical-read-bank.md) needs degree three and hence cubic complexity.

For the same lower bound as before, add one common filler location of Hamming weight greater than $d$ to the reference singleton and to each of the subcube witnesses (assume $h>d$). Their moments still differ at just the named degree-$d$ read. Each augmented subcube now has size $K$ and forces its exact tail; it misses the reference's zero label, so that tail spends $K+2$ on the reference.

For the upper bound, first read all moments through degree $d$, including parity. If two distinct charge supports of size at most $K$ agree, their symmetric difference annihilates these moments. It has weight at most $2K=2^{d+1}$, hence exactly that weight; the two supports are disjoint and both have size $K$. Moreover their union is an affine $(d+1)$-flat. To see the latter equality condition in the support bound, intersect the union with any affine hyperplane. The restriction annihilates degree through $d-1$, by multiplying the original degree-$(d-1)$ tests by the affine indicator of that hyperplane. Whenever both intersections are nonempty, each therefore has weight at least $2^d$, forcing a balanced split. Every Fourier coefficient of the union indicator is consequently either zero or of full absolute value $2^{d+1}$, the latter exactly for characters constant on the union. Parseval forces the affine span to have size $2^{d+1}$, so the union fills its span.

Given the degree-$d$ answers, choose any compatible support. If there is no other candidate, stop. Otherwise there are two cases.

* If one candidate has affine dimension $d+1$, the entire flat of any difference is its affine span. There is just one other candidate, its complement within that flat. Choose any $d+1$ coordinate positions whose projection is full rank on the flat's direction. The product of those coordinates sums to one on the difference (there is exactly one point with all those coordinates one), so one more physical read separates them.
* Otherwise choose a candidate of affine dimension $d$. Since it contains $2^d$ points, it is a full $d$-flat. Every other candidate must be a parallel $d$-flat, since their union with this one is an affine $(d+1)$-flat. The common $d$-dimensional direction is now known. Choose $d$ coordinate positions whose projection is invertible on that direction. Each parallel flat has exactly one point with all those coordinates one. Appending one other coordinate at a time to this fixed degree-$d$ moment reads every remaining coordinate of that point. These at most $h-d$ more physical queries identify the translate.

A candidate of affine dimension greater than $d+1$ cannot have a collision in the first place. This gives at most $\sum_{i=0}^d\binom hi+\max(1,h-d)$ physical reads, and establishes the leading bound. The result concerns information before choosing a binary lane tail, not a claim of arbitrary control over the prime-gap array.
