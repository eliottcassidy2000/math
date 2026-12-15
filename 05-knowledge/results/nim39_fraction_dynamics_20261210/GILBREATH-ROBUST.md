# Prime cuts survive insertions, deletions and unbounded replacements

**PROVED using the [adjacent-split inequality](GILBREATH-SPLIT-ENTROPY.md).** Even if a fixed positive fraction of the gaps can be rewritten to arbitrary size, a dense list of primes cannot be made to produce a long exact two-height strip at any depth through $1.01\log_2\log X$. The constants below are small. The main point is that the proportion of allowable edits is independent of the depth. At these depths *every* output cone can meet edits.

The [physical wheel decoder](../../../research/gilbreath_wheel_preserving_physical_gap_edit_distance_20261215.md) prices changes that preserve individual labels modulo a wheel and targets parity. Here the changed list need not respect a wheel or remain prime. We test ordinary heights, including changes invisible in parity. The basic issue is how to count possible prime inputs when no number of bits has been allocated to write the replacements.

## Statement

Use $L=\log X$, $U=\log_2 L$, $\gamma=10^{-5}$, $\alpha=10^{-6}$, and
$$
  \exp(L^{1-\gamma})\le H\le X.
$$
In an interval of length $H$ in $[X,3X]$, take **any** increasing list of $N+1$ odd integer labels, $N\ge H/L^{1+\alpha}$. Take their $N$ half-gaps. The following operations are allowed together.

* Count one fault per nonprime label. Prime labels can already be an arbitrary subsequence, with no charge for skipped primes.
* Change each original half-gap by at most $L^\alpha$ at no charge. In addition allow single-site insertions, deletions and substitutions at cost one fault each. All resulting gaps must be positive integers. Their sizes and sum are unrestricted.

Allow at most $\alpha N$ faults in total. Write $a$ for the resulting tape of length $M$, $Da_i=|a_i-a_{i+1}|$. Take any integer $0\le d\le1.01U$, and any integer $\lceil U\rceil\le R\le\lceil U^2\rceil$. Put
$$
     k=\lceil R^2\log^2(2+U)\rceil .
$$
For sufficiently large $X$, at least **$0.8M$ starts** of length-$k$ blocks in $D^da$ satisfy the following alternative for **every** catalog of at most $R$ arbitrary integer centers. Call a letter outside tolerance $L^\gamma$ of all those centers a miss.

1. More than $\gamma k$ letters are misses, or
2. more than $R$ misses exceed $L^2$.

In particular there are at least $0.8MR/k$ misses in the whole row against a fixed catalog. The conclusion holds even for catalogs chosen separately on different short blocks in the local statement. If the new tape has sum $O(H)$, there are at least **$0.7\gamma M$** misses globally. Indeed only $O((k+d)H/L^2)=o(M)$ blocks can have any input above $L^2$, and an output cannot exceed the input maximum. Each miss lies in at most $k$ blocks.

For an unedited prime list the density premise holds in every window of length $X^{17/30+\epsilon}$ and almost all of length $X^{2/15+\epsilon}$ by [Guth and Maynard, Corollaries 1.3–1.4](https://arxiv.org/html/2405.20552v2#S1). The statement for shorter windows is an implication with an explicit size premise, with no prime-count lower bound asserted there.

## 1. Projecting away the arbitrarily large entries

Put $B=\lceil L^{1+2\alpha}\rceil$, $s=k+d$. Fix any set $I$ of at least $(1-\gamma)k$ positions among the first $k$ of a length-$s$ input. Bound its entries on $I$ by $B$ and impose no cap elsewhere. Call the length-$k$ output bad if **some** catalog violates both alternatives. We claim that the number of different restrictions to $I$ admitting a bad completion is at most
$$
                         2^{(1-0.00004)kU}.                         \tag{1}
$$

For each restriction choose just one such completion and catalog. Describe its output as follows. For hits record a center index and an integer error. For misses up to $L^2$ record the value itself. Give each larger miss its own free integer variable. Record the types of the sites. The description costs at most
$$
    (\gamma+2\gamma+o(1))kU
$$
bits, **without writing** the centers or the large misses. Include as free variables also the $d$ heights at the right boundary $(t,s-1-t)$ for $0\le t<d$. In total there are $\ell\le 2R+d$ unknown scalars. The right boundary here consists of the last sites of the successive rows. Equivalently one may use the right edge of the first $k$ columns, at $(t,k)$ for $0\le t<d$ instead. Use this latter convention below.

### What the decoder needs from the free variables

Use the half-integer tie rule and the right-to-left exposure of the [split proof, Sections 1 and 2](GILBREATH-SPLIT-ENTROPY.md). For any already supplied signs in completed columns the recurrence
$$
                 A(t,i)=A(t,i+1)\ \pm\ A(t+1,i)
$$
makes all those entries integer affine forms in the unknowns. For the next column in $I$, a tentative real starting point $z\in[0,B+1]$ evolves, after specified signs, as $\pm z+c$ with $c$ another such form. The next comparison is a cut of the original $z$ interval at an integer affine threshold. Its position clipped to $[0,B+1]$ suffices to compute the exact uniform split fraction $Q$. On finishing a column the formula for its actual gap only needs to be evaluated in $[0,B]$ if $i\in I$.

There is a single finite description of size $o(kU)$ bits which supplies **all** these answers for **every** sign history. In expanding the recurrence a path makes at most $d$ vertical steps and at most $k$ horizontal steps. The sum of the absolute coefficients including the constant term is at most
$$
             D=(4(k+d+2))^{d+4}(\lceil L^2\rceil+B+2)
$$
even for the thresholds and their differences with integers $0,\ldots,B+1$. Indeed there are at most $(d+1)(k+d+1)^{d+1}$ stopped paths by choosing the times of vertical steps and the stopping time. A threshold sums at most $d+1$ driver forms, and boundary and output forms have size at most $\lceil L^2\rceil+2$.

Take the signs, including equality, of **every** affine form with integer coefficients bounded by $D$ in absolute value. There are at most $J=(2D+1)^{\ell+1}$ forms. The number of realizable sign vectors is at most $\sum_{j=0}^{\ell}2^j\binom Jj$. Indeed adding a hyperplane splits only faces it cuts, with at most two extra faces per intersection face in dimension one less. Faces contained in it contribute no increase. Induction gives the bound, including degeneracies. The index of the realized vector costs
$$
         O((\ell+1)^2\log D)=O(R^2 U\log(2+U))=o(kU)
$$
bits. It gives all comparisons of thresholds with the small integers, and hence their clipped values exactly. A supplied sign in an unbounded column can be used in the inverse recurrence without knowing the size of its driver. This is why the code need not bound a single replacement value.

### Entropy after projection

Suppose (1) fails and sample a restriction uniformly. As side information give the preceding descriptions and all signs in the $k-|I|$ omitted columns, at extra cost at most $1.01\gamma kU$. Then expose the $n=|I|d$ remaining signs in column order. Let $S$ be their joint conditional entropy given the side information. Use $P$ for the successive conditional probabilities of minus and $C$ for the summed expected binary relative entropies against $Q$. The clipped comparisons make $Q$ known at the decision. The restriction is recovered at the end. Therefore
$$
 S\ge (1-0.00004-3\gamma-1.01\gamma-o(1))kU,\qquad
 S+C\le |I|\log_2(B+1).
$$
The latter uses the telescoping product of retained lengths separately on each bounded column. The first bound already rules out $d=0$. For positive $d$ it forces $d\ge(1-0.000081)U$ eventually, $1-S/n<0.0100$ and $C/n<0.0001$.

As in (3) of the split proof the mean squared deviation of $Q$ from $1/2$ is below $0.0042$. But the change-bit encoding forces more than $0.43$ of adjacent signs to switch in expectation. At least $(0.215-o(1))n$ switches are minus to plus away from the time boundaries. Discard also those whose left neighbor is missing, losing at most $(1+\gamma k)d$. Inequality (4) there uses only that pair of columns and their actual drivers, regardless of driver size. Its lower bound on the mean square is at least $(0.215-0.00002-o(1))/50>0.0042$. This proves (1).

## 2. Counting original lists, with arbitrary alignment

Fix an alignment of the old and new tapes. Pair retained gaps in order, charging substitutions and allowing gaps on either side. This standard alignment is also obtained by following the surviving original letters through an edit script, at no greater cost. At each new site group the original deletions immediately preceding it, followed by the paired original if present. Ignore trailing deletions. Thus every length-$s$ new block has a consecutive original segment, possibly empty.

For each new block charge its insertion, deletion and substitution operations and the nonprime **left** labels of consumed original gaps. Each global fault is counted at most $s$ times. Hence at most $(\alpha/\gamma)(s/k)N$ starts have charge above $\gamma k$. At most $O(sH/B)=o(N)$ meet an original gap exceeding $B/2$, by summation on the original list alone. Work on the remaining starts. They have $s'=s+O(\gamma k)$ original gaps and at least $s-\gamma k$ marked prime left labels. Take $I$ to consist of matched, nonsubstituted sites in the first $k$ new positions. Their new values are $\le B$ and $|I|\ge(1-\gamma)k$.

For a bad new block, (1) bounds its possible restrictions. To recover an original layout, specify the alignment and label marks in $O(k)$ bits. Each matched gap on $I$ has at most $2L^\alpha+1$ original choices. At most $\gamma k+d$ other original sites remain, each with at most $B+1$ choices. This includes all deleted and substituted values. Thus the number of candidate marked original layouts is at most
$$
 2^{(1-0.00004+\alpha+(1+2\alpha)\gamma+o(1))kU}.                \tag{2}
$$
No new global list or fault set has to be fixed in this bound.

For $j\ge s-\gamma k$ marked labels of a layout use the [uniform Selberg calculation](../../../research/gilbreath_actual_prime_loglog_depth_small_alphabet_sieve_20261214.md), retaining $\log H$ instead of replacing it by a fixed fraction of $\log X$. Specifically $z=H^{1/20}$ and $y=z^{1/(Cj)}$ there give an upper bound on original translates of
$$
 H\left(\frac{C'j\log(2j)}{\log H}\right)^j
 \prod_{p\mid\mathcal D,\ p>j^3}(1+j/p) +O(H^{3/10}),
$$
where $\mathcal D$ is the product of pairwise spacings of marked labels. The restriction $p>j^3$ and the diameter $O(kB)$ give log product $O(U)$ by counting divisors that are prime, since $\log\mathcal D=O(j^2 U)$. The main term is at most $H\,2^{-((1-\gamma)^2-o(1))kU}$. The exponent saved exceeds the one in (2) because
$$
            (1-\gamma)^2>1-0.00004+\alpha+(1+2\alpha)\gamma .
$$
Also $kU=o(\log H)$. Therefore even after summing (2) and multiplying by $s+1$, the total is $o(N)$. The multiplicity factor suffices for any one list. Starts having the same original cursor occur during a string of insertions or on the next consuming site. A retained block consumes at least one original site, so only the last $s$ starts there matter.

Subtracting all losses from $M-s+1$, with $|M-N|\le\alpha N$, leaves at least $0.8M$ starts. All estimates are uniform in the stated ranges. This proves the theorem.

## Implication for the two-level obstruction

In a [positive record](GILBREATH-POSITIVE-RECORDS.md) with $M_{\rm local}<2q$, every letter is $m$ or $m+q$. Such an interval cannot cover a complete tested cut, even after the permitted editing of its supporting input. For a many-level record the same applies if its heights admit the small catalog, with any spacing between levels. With $R=\lceil U\rceil$ and no cap on either tape of new values or centers, the guaranteed missed fraction is of order at least $1/(U\log^2 U)$.

**Boundary.** This is a height test. An arbitrarily long list of different multiples of three escapes it. Nor does the argument turn a late record into an early two-height interval. A maximum early depth of $1.01U$ still leaves a large gap to the depths needed for Gilbreath.

