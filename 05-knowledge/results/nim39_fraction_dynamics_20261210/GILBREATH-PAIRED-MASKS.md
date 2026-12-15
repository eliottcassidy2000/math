# Rank saved by pairing the two switches around a gap

**PROVED.** In the [switch rank theorem](GILBREATH-SWITCH-RANK.md), suppose the selected winner goes through a positive $\{1,4\}$ stage at time $T$ ending in three. Use the same consecutive odd-prime half-gaps from 3, target of height at least two at $0\le x\le16,384$ and depth at least $268,599,296$. Let $R$ count the four-runs on the stage base. Let $H$ count the runs having at least one four **facing a one** whose actual source is a top half-gap of height eight or more.

* If the selected four has top origin at most seven, then $R\ge4095$ and
  $$
                       3R+2H\ge16,379 .                               \tag{1}
  $$
  At $R=4095$ there must be at least **2,047 runs with an expensive boundary winner**. Those winners each lose at least five units through their switch to three.
* If **every** four has low origin (at most seven), at least **5,460 distinct top sites** must supply them, except at $T=2,3$ where at least **4,094** must. For $T\ge8195$ at least **8,189** must. It suffices that all boundaries facing ones have low origins, since every run has such a boundary and the selected four is one of them.
* The first 16,384 output rows of this stage must have at least **201,195,520** threes in total when the selected origin is low. The same count of odd multiples holds for any single odd stage carrying the full rank. These are counts of sites, with no assertion of independence.

The two savings below use the depth modulo a dyadic width and the low bit of a physical distance. Together they give a deadline for odd payments even without a bound on the origins.

## The two columns for each occupied residue

Use dyadic width $B$, and let $\rho$ be the rank of the rectangle of prime labels after XOR of adjacent rows, as in [the interpolation proof](GILBREATH-SWITCH-RANK.md#proof-by-interpolation-directly-on-changes). Write $v=0,\ldots,B-1$ for a column index. On a stage starting at $r$ each large addition uses pairs
$$
                     (j,s)=((r+1)\bmod B,\, (c_0-m-1)\bmod B)
$$
where $m$ is a switch position and $c_0$ the first label index of the rectangle. All row vectors from this pair are in the span of
$$
 M_{j,s}(v)=\binom{v+s}{j}\bmod2,\qquad
 C_{j,s}(v)=1[v+s\ge B]M_{j,s}(v).
$$
Indeed the two carry cases select $C$ and $M+C$. This holds after differencing rows too. The small additions cost at most four dimensions per stage.

**First saving.** The full masks lie in the binomial space of orders $0,\ldots,j$ by Vandermonde. The carry masks vanish for $s\le j$ because the remainder on the carry side is less than $j$. Hence $U$ occupied residues have total cost at most
$$
               U+\min(U,j+1,B-1-j).                                 \tag{2}
$$
Split a stage after $p<B$ steps as in the switch proof. The first piece costs at most four. Apply (2) to the remaining piece at $j=(r+p+1)\bmod B$ and $U=U_i(p)$, the number of residues with odd output at step $p+1$ of the stage. It costs the displayed quantity plus four. For one stage carrying $\rho=B$ this forces
$$
                     U_i(p)\ge B-8-\min(j+1,B-1-j).
$$
A stage ending earlier would violate this for $B=16,384$. Summing over the $B$ possible $p$ gives at least $3B^2/4-8B$ actual cells since the sum of those minima is $B^2/4$. At $p=0$ omit the first four. For $r=2,3$ this gives at least $B-r-6$ switches, hence at least 8,188 runs in either case.

## A filtration by the date of the last odd payment

**Second saving.** Take two different physical switches at distance $a\ge1$ on a stage with low order $j$. Put $k=2^{\nu_2(a)}$. The sum of their full masks belongs to the span of the first
$$
                     \max(0,j+1-k)                                  \tag{3}
$$
binomial columns, starting with order zero. In fact $M_{j,s}$ is periodic modulo $B$ by Lucas. Use a positive shift by $a$ in one orientation. In $(1+z)^a+1$ the lowest surviving degree is $k$, so the shifted sum lowers the order by at least $k$. This includes the zero sum at $k\ge B$.

Use the odd stages ending after cutoff $a_0$ in the switch proof. Let $J$ be their number and $S$ their total number of physical switches. Choose any disjoint pairs of switches **within** stages. If $E$ pairs have (3) at most $b$, then
$$
       \rho-\lfloor(a_0+1)/B\rfloor\le 2S+4J-E+b .                   \tag{4}
$$
Keep one full mask per pair, and both carry masks. The $E$ leftover sums together cost at most $b$ because they belong to the same initial binomial space across all stages. Repeated residues are harmless. At $k\ge B$ the carry masks agree too and one can save a second unit for that pair.

For a string of $a$ ones between facing fours on row $T$, if neither endpoint pays oddly **after absolute time $c$** on its way from the top, then $k>T-c$ by the [low-bit lemma](GILBREATH-EXIT-MERGERS.md#the-low-bit-of-the-intervening-run). Thus (3) is at most $c+1$, since $j\le T+1$. The implication is automatic also at $T\le c$. The same reasoning applies to even endpoints and intervening odd entries. The two switches per internal odd string form disjoint pairs even when a single even site flanks two odd strings.

## Applying the savings on one actual chain

Use cutoff $a_0=3$. A [low selected source](GILBREATH-LOW-ORIGIN-RUNS.md#4-a-loss-on-the-selected-winner) leaves just this odd stage to carry the full rank, and each boundary four with low origin has made its last payment by time three. The $R-1$ internal strings therefore give at least $R-1-2H$ pairs for (4) with $b=4$. Using $S\le2R$ gives (1). At $H=0$ the result is $R\ge5460$. Separate runs require separate low sources except at depths two and three. At those two depths (2) requires 8,188 runs, and no source can cover three runs in so few steps. For $T\ge8195$ every low pair has $k>T-3\ge8192$, hence $k\ge16,384$. The second saving on the carry gives $B\le 4R+4-2(R-1)$ at $H=0$.

More generally if this is the one charged odd stage carrying full rank and $F_c$ internal strings have an endpoint paying oddly after time $c$, (4) gives
$$
                         F_c\ge B-3R-c-6 .                           \tag{5}
$$
It suffices to count strings with $k\le T-c$, since all others already give the saving. Each counted string forces a payment after time $T-k\ge c$ on one of its two winners. **At most two such strings can use the same payment cell.** At age $u$ before time $T$ all terminal descendants of the cell lie in an interval of diameter $u$. A charged string has length $a\ge k>u$ with at least one of its two facing sites in that interval. Three disjoint strings of this kind cannot all touch the interval at a facing site, since the middle string alone would separate the outer two by more than $u$. Thus the positive part of (5), halved and rounded up, lower bounds distinct odd payment cells even allowing mergers.

**OPEN.** Several disjoint payments can still lie on different branches. Conversely, a single selected source of height eight can afford a total loss of five through arrival at three. Neither counting result excludes that survival.

## Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_paired_masks.py` here. The [checker](gilbreath_paired_masks.py) covers all 5,460 translated masks and 294,132 ordered unequal shift pairs for widths $2,4,\ldots,64$, grouped by order and low bit. It also tests 87,360 words of lengths 3 through 8 over $\{1,2,4,5\}$ and 1,500 seeded long two-level words of lengths 24 through 105. On the hot apices it checks (2) at the best of the possible splits and (4) at every budget $0\le b\le B$, over all alignments of maximal rectangles for the tested widths through 32. Of 142,431 tested budgets, 59,879 give a positive net saving in (4).
