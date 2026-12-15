# Actual prime fours with a common low origin have just two exceptional depths

**PROVED for consecutive odd primes, at all depths.** Take top half-gaps $g_i=(p_{i+1}-p_i)/2$ from $p_0=3$ and $A(T,x)=(D^Tg)_x$. In any interval of a row containing only ones and fours, trace each four to its actual larger-parent source. A single top site of height at most seven can supply fours in **two different four-runs** only in these cases, up to reflecting the entire indicated word:

| Top source | Depth $T$ | Top half-gaps supporting the two facing fours | Output |
|---:|---:|---|---|
|6|3|$(5,6,6,1,2,b)$, $b\in\{1,3\}$|$(4,1,4)$|
|7|2|$(3,3,7,2,b)$, $b\in\{1,3\}$|$(4,1,4)$|

Each listed occurrence actually gives a merger. Both directions hold with arbitrary larger gaps elsewhere. In particular at **every depth $T\ge4$**, two runs sharing a top source force that source to be at least eight. The test concerns the source of those two runs. To apply it to the chosen winner of a three, one of the runs has to contain its winning four.

This uses the [low bit of the separating length](GILBREATH-EXIT-MERGERS.md#the-low-bit-of-the-intervening-run), the [short launch from a six](../../../research/gilbreath_height_six_to_three_short_period_bridge_20261214.md) and a constraint on how two related exits evolve after meeting the same ancestor. No upper bound on prime gaps, prime randomness or zero-density estimate is used.

## 1. The residue restriction and the separation clock

For a word of half-gaps beginning above 3, the cumulative sums starting at zero miss a class modulo three. Otherwise the corresponding odd prime labels hit zero after multiplying by two and translating. In particular no two neighbors can have the same nonzero residue. The small local patterns using this restriction below all lie within four sites of a six or seven. Neither height occurs among the first ten half-gaps, as seen directly on the primes from 3 through 37.

Paths from positive sites are unique. They preserve weak order because each backward step stays or moves one site right. If a source supplies more than one run, take two successive such runs. All positive sites between two descendants have the same source. We may take the two facing fours, separated by $a\ge1$ ones. The distance between them is $a+1$.

If they have a common ancestor at time $u$, and both have paid nothing after time $v\ge u$, then
$$
                  T-v<2^{\nu_2(a)}\le a\le T-u-1 .                    \tag{1}
$$
The left inequality is the low-bit test. Its contradiction requires only that neither endpoint paid oddly after time $v$. The last inequality is the speed limit from the common ancestor. If $v=u+2$ this forces $a=T-u-1$ to be a power of two. Both paths must then have gone in opposite extreme directions at every step from that ancestor.

A positive top pays at least one on the first step. From a five this leaves no further payment before reaching four, so (1) with $u=0,v=1$ already excludes two runs. Smaller sources cannot reach four at positive depth.

## 2. A source six

The first retained height is four or five, according as the first payment is two or one. A child five that will supply a four has to leave five by time three. In detail, during unpaid survival of that five the whole supporting first row is divisible by five by the [route gcd identity](GILBREATH-ROUTE-GCD.md). Thus the top gaps are all $1\bmod5$, as the initial pair is $(6,1)$ in some order. Four successive such gaps would traverse all five prime residues. A four-gap word containing the six is above prime 5, so this is impossible. Hence both paths have reached four by time three.

They must pass through the **same child** at row one. Otherwise the two neighbors of the six must be chosen from 1 and 2. The equal choices $(1,6,1)$ and $(2,6,2)$ exhaust the three residues. With different neighbors one child has height four. To survive the next step it needs a zero immediately beside it. On the inner side is the five and on the outer side a zero would require adjacent twos, also impossible. Two runs require at least two steps.

The shared child must be five, since an unpaid four cannot split into two separated runs by (1). Depth two is too early to separate from a common child. Apply (1) with $u=1,v=3$. The gap is $a=T-2$, a power of two, and the paths go straight outwards from the common five.

At row two the two children of the five have heights in $\{4,5\}$. Their difference becomes the middle value of the three-site interval at row three. Equal heights give zero. Different heights give one. Thereafter the first neighbor inside the leftmost winning four evolves by $z\mapsto4-z$, since the flanks move straight outwards and stay four. Starting at zero it never gives one. Starting at one it gives one only at odd $T$. Since $T=2+a$ and $a$ is dyadic, only **$T=3$** remains.

To recover the top word, the child five needs a zero on one side and a one on the other in row one, to give the mixed children five and four. The zero must come from two sixes, since two ones are forbidden. Reflect so the middle top entries are $(6,6,1)$. The one beside the five requires the next gap to be 2. To obtain the flanking fours at row three, row one must be $(1,0,5,1,1)$, giving $(1,5,4,0)$ at row two. Thus the outside gaps are $5$ or $7$ on the left and $1$ or $3$ on the right. The prefix $(7,6,6,1)$ exhausts the residues modulo three, which leaves precisely the indicated word. Direct differencing also verifies the common source.

## 3. A source seven

A neighboring one is forbidden beside a seven. The first payment is two or three, giving five or four. A five cannot persist at the next step since its creating pair $(7,2)$ could have a zero neighbor in row one only through adjacent sevens or adjacent twos. Both are forbidden. Thus both paths have reached four by time two.

Apply (1) with $u=0,v=2$. They travel straight outwards and $T=1+a$ with $a$ dyadic. The first two children in $\{4,5\}$ give zero or one between the flanks at time two. As above only the one works, and now only at even $T$. Thus **$T=2$**. Reflect so the four is on the left. The center triple is $(3,7,2)$ and the required row one is $(0,4,5,1)$, yielding the second line of the table.

## 4. A loss on the selected winner

Suppose a target in the [prime switch panel range](GILBREATH-SWITCH-RANK.md) has an actual winner stage with base in $\{1,4\}$ and endpoint three. The winning four pays one at the transition. Let $T$ denote the base time.

If the chosen winner started at height at most seven, it entered four by time three as above. All its earlier odd stages in the positive decomposition end by time two, since the heights decrease strictly from stage to stage. Later stages can end only at two, since the target is at least two. Thus the prime rank inequality with cutoff three charges **this one stage alone**. Its switches occupy at least 8,190 residues modulo 16,384 and it has at least 4,095 four-runs. On each of its first 16,384 output rows there are at least 8,188 distinct residues carrying threes.

Consequently if every four-run feeds back to the same top source as the selected four, that source has height at least eight. Indeed a common origin for representatives of 4,095 runs needs $T\ge 2(4095-1)$ by spatial separation, well past either exception. On that one actual winner the loss through arrival at three is at least **five**, including the unit at the final switch. More locally, for $T\ge4$ even one additional run sharing the chosen source suffices for this loss. If all fours in the panel have top origins at most seven, the separate-run requirement forces at least 4,095 distinct sources at $T\ge4$. No cap on intermediate cells outside the selected routes is required.

## 5. Disjoint triangles when the sources differ

For the same stage write $d$ for its span and $R$ for the number of four-runs. Mark each run containing at least one four with top source at most seven. Choose one such representative per marked run. At $T\ge3$ each representative at $x$ has **only multiples of four** on its supporting interval $[x,x+T-3]$ at time three, by the route gcd identity and the payment deadlines above. Two such intervals cannot overlap or even abut. Their union would then be divisible by four and so would every terminal cell between their representatives, including an intervening one. The resulting triangles are disjoint, with at least one unused site between their bases. This works even when the intervening runs have unrestricted origins.

Thus at most $1+\lfloor d/(T-1)\rfloor$ runs are marked for $T\ge3$. If the selected origin is low and the target is in the panel range, at least
$$
             \big(4094-\lfloor d/(T-1)\rfloor\big)_+
$$
whole runs are supplied exclusively from heights at least eight. This count alone cannot assign their losses to the selected winner.

If **all** fours have low origins, they require at least 4,095 distinct top sites except at $T=2,3$, where at least 2,048 still suffice as a lower bound. Indeed at either exceptional depth one site can reach at most two runs by the speed limit. For $T\ge3$ every intervening string of ones has length divisible by the least dyadic $P>T-3$ by (1)'s low-bit argument, which needs no common ancestor for this half of (1). In particular $d\ge(R-1)(P+1)$. At $P\ge16,384$ the two switches bordering each internal string of ones occupy the **same residue**. Thus there are at most $R+1$ switch residues and the lower bound improves to $R\ge8,189$.

This is a merger-versus-dispersion result. A large source may be able to pay five and still finish hot. The proof also permits many smaller distinct sources. Neither alternative closes Gilbreath.

## Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_low_origin_runs.py` with NumPy. The [checker](gilbreath_low_origin_runs.py) first finds just the displayed patterns and reflections among 61,397 mod-three-admissible six-entry words containing six and 5,841 five-entry words containing seven over $1,\ldots,9$. The proof above imposes no nine-height cutoff.

Independently trace both endpoint sources on the first 4,000,000 odd-prime half-gaps from 3, ending at 67,867,999. These counts use every $(4,1,4)$ of the stated depth with the specified common source, including overlapping occurrences.

| Source | Last parameter $b$ | Forward count | First prime | Reflected count | First prime |
|---:|---:|---:|---:|---:|---:|
|6|1|10|1,027,717|8|2,805,161|
|6|3|6|21,696,127|3|27,933,967|
|7|1|135|16,421|129|4,967|
|7|3|100|941|86|74,287|
