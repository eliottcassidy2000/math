# An exact entrance test for a four paying one into three

**PROVED for positive integer half-gaps.** Fix **every** top prime sign bit and a proposed entrance depth $k$. At the wall, two explicit binary words block the entrance, in addition to the later zero-window test. If these tests pass, positive half-gaps with the exact prescribed signs produce a first failure of height two through **that** entrance. The construction extends the [ternary strip](GILBREATH-TERNARY-STRIP.md) back through the switch and all the way to a positive top row. It does not guarantee prime labels.

This separates two interpretations of disagreement with a reconstructed orientation. An integer realization can reproduce the complete prime sign sequence. The actual prime gaps must pass **additional** arithmetic tests. In particular, the construction below with $k=3$ fails the [primitive cut test](GILBREATH-FOUR-DATES.md) at sufficiently large depth.

## Statement at all depths

Take binary $w_0,\ldots,w_n$, $w_0=1$, $w_n=0$, $s=\max\{i:w_i=1\}$, $u=n-s$. Choose $2\le k\le s$, put $j=k-1$. Call $g_0,\ldots,g_n$ a lift if the entries are positive integers, $g_0=1$, and for $A(t,x)=(D^t g)_x$ with adjacent absolute difference $D$ one has
$$
 A(t,0)=w_t\quad(t<n),\qquad A(n,0)=2.
$$
Thus the final cell is the first failure. Require that its unique positive winner pay one at $k$ on going from four to three, stay at three through $s$, pay one at $s+1$ and stay at two thereafter. Earlier payments are free parameters.

Such a lift exists **if and only if**

1. every length-$u$ window of $w$ starting at $k,\ldots,s$ is nonzero, and
2. the length-$u$ window at $j$ is neither $10^{u-1}$ nor $0^{u-1}1$.

When it exists there is one with $\max g_i\le 2^{k+1}$. For a fixed wall the test of *every* $k$ takes linear time by counting ones in sliding windows and keeping a suffix flag.

The top parities of **every** lift are forced. They are the binary Pascal transform $b_i=\bigoplus_{a\subseteq_{\rm bit} i} w_a$ by differencing modulo two and Pascal inversion. Starting at 3 and adding twice each gap therefore gives a unique sequence of residues modulo four. To use the test on genuine primes $p_0=3,p_1=5,\ldots$, compute $w$ from $f_i=(p_i-1)/2\bmod2$ by transforming $b_i=f_i\oplus f_{i+1}$. Every successful lift then has the actual $f_i$ through $n+1$. All parity-based direction reconstructions on the three, and every binary rank statistic of these signs, agree exactly.

## Necessity

The last-one identity gives the row-$s$ prefix $1^u3$. By the [route gcd identity](GILBREATH-ROUTE-GCD.md) the row-$k$ suffix from column $u$ through $n-k$ consists of multiples of three. The previous row on the enlarged suffix is therefore constant modulo three, necessarily one since the selected switch has parents 1 and 4. The marker $q_t=A(t,u-1)$ is nonzero modulo three for $k\le t\le s$, by tracing $q_s=1$ back through folds against multiples of three. Hence the first test, since consecutive wall zeroes force equally many zeroes in the starting row.

At the entrance $q_k=|A(j,u)-q_j|$ forces $q_j\not\equiv1\bmod3$. Either exceptional window in test 2 would force $q_j=1$. With an initial one and then zeroes the whole prefix is ones, by repeated equality. With initial zeroes and a terminal one the prefix consists of those zeroes followed by one. The latter follows by repeated differencing against zero. Both arguments use actual wall safety up to $n-1$.

More generally if the last positive payment before the final one is $m$ into odd $X=h+1$, the marker gives $q_j\equiv m\pm1\bmod X$. Here $A(j,u)\equiv m\bmod X$ since the selected parents differ by $X$. This also explains why projecting the lift down to a single orientation loses a constraint.

## Sufficiency, including the earlier rows

Recover the required parity vector at row $j$ by the Pascal transform of $w_j,\ldots,w_n$. Let $p$ be its first $u$ bits. Beyond $p$ replace each bit $z$ by $4-3z$. Thus the suffix beginning at $u$ has alphabet $\{1,4\}$ and from row $k$ on has alphabet $\{0,3\}$.

If $p=0^u$, keep the zeroes. The first bit of the suffix must be one, since otherwise the window at $k$ would vanish. The next prefix is then $0^{u-1}1$. Otherwise test 2 excludes $p=1^u$ and $p=0^{u-1}1$ by Pascal inversion. Add two to the last bit of $p$. If this makes three and its predecessor is zero, change that predecessor to two. These changes leave the first entry untouched, since the excluded cases remove $u=1$ and the offending two-letter prefix $01$.

The next prefix has entries at most two, its last entry is one or two, and its first nonzero entry is one. Indeed the last pair meets the suffix by comparing 2 or 3 to 1 or 4. Inside the prefix the possible 3 is preceded by 1 or 2. Among the original bits before the final position there is a one. If those bits change, their first change still has difference one, even if the penultimate zero has been raised to two at a transition from one. If they are constant they are all ones, followed by a raised two. This proves the claim in every case.

The [integer strip transition](GILBREATH-TERNARY-STRIP.md#the-integer-states-and-the-binary-shift) now applies. Its last marker stays one or two, and viability persists until a whole parity window vanishes. Test 1 keeps the wall safe through $s$. There the row is $1^u3$ since the first $u+1$ parities are one, by inversion of $10^u$. This gives the claimed failure. Tracing the three back through $\{0,3\}$ is lossless, and at $k$ it comes from 1 and 4.

To prepend a row above one with entries $a_i\le D$, start with the prescribed earlier wall value $z\in\{0,1\}$. From a current $z$ append $z-a_i$ if this is positive, and $z+a_i$ otherwise. This realizes all absolute differences and stays in $[0,2D]$. The top starts at one, so every one of its entries is positive. Repeating from $D=4$ proves the bound. This is a lift of the complete word with the prescribed wall, not just a completion below a cut.

## Whole prime forecasts with synthetic first failures

**PROVED for every record.** Start with the actual odd primes. Whenever the binary wall first completes a run of $u\ge2$ zeroes, the first test holds at every entrance before $s$. At $k=3$ the second test passes because the real wall starts $10111111$, in particular $w_2=w_3=1$. The lift has maximum half-gap at most 16 and pays exactly at
$$
                        1,\quad2,\quad3,\quad s+1 .
$$
Indeed row one starts at zero and its next entry is one. The construction keeps all subsequent entries positive. The selected four in row two is at column at least $u$, so it pays a positive amount coming from row one, and the top is positive. No assertion of infinitely many such records is needed or made.

**FINITE-EXACT.** The following smaller lifts also pay exactly one at each of those four dates. The listed triple feeds the selected four in row two. Turns count direction changes internal to the steps $4,\ldots,s$.

| Last row $n$ | $u$ | $s+1$ | Total paid Nim weight | Triple start | Lift triple | Maximum lift gap | Unpaid turns | Last true prime matched mod 4 |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 986 | 8 | 979 | 6 | 464 | 1,6,7 | 8 | 527 | 7,823 |
| 46,792 | 15 | 46,778 | 9 | 23,366 | 2,1,6 | 8 | 23,382 | 569,717 |

Nim weight counts one-runs in the date. Each winner goes $6\to5\to4\to3\to2$. The second uses **all 46,794 prime signs** through the stated endpoint. The first uses the same budget six as the earlier [aligned construction](GILBREATH-ALIGNED-LOSS.md), with none of its required alignment.

Run **python3 -B gilbreath_orientation_lift.py**. For $3\le n\le11$ all binary walls starting at one and ending at zero and all $2\le k\le s$ give 4,270 constructed cases and 10,092 exclusions. The program checks the whole integer triangle for each constructed case. For the two large examples it sieves through 599,999, uses binary Pascal inversion, and recovers the winning switch by recursive dyadic differencing. To lift with a ceiling, keep each reachable ordered pair $(x,y)$ of consecutive gaps and append every allowed $z$ with $||z-y|-|y-x||$ equal to the prescribed row-two entry. At the selected four require both earlier payments to be one. The proof above certifies the remaining triangle.

**Boundary.** Even a comparison of *all* prime signs to a reconstructed orientation cannot by itself rule out these lifts. The smaller examples use the true prime residue word and a different integer source tape. To prove a payment on the actual path one needs information that varies on this fiber, for example [the source and fifth-power tests](GILBREATH-TWIN-PATH.md) or a genuine prime cut at the moving depth.
