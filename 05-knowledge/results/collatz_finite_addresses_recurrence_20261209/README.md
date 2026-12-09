# Finite Collatz addresses, dyadic returns, and a logarithmic debt bound

2026-12-09. Extends [the affine height-cap criterion](../collatz_affine_height_survivor_cones_20261209/README.md) and takes the finite positive-integer view of the earlier [repetitive-word/Diophantine work](https://github.com/eliottcassidy2000/math/blob/871135adf933019dad0b0d9df70e9a7627510b92/05-knowledge/results/collatz_procgen_20260922_hard_class.md). The earlier work treats rationality of the whole 2-adic coordinate. These arguments concern positive-integer address height, and use actual distinct positive values to bound real debt. They do not settle arbitrary survivor branches.

## 1. What the field-with-one-element model keeps and forgets

Use the finite pointed-set convention for an F1 vector space, e.g. [the pointed-set model in *Categorical bialgebras arising*](https://ora.ox.ac.uk/objects/uuid%3A080792b4-447b-423a-8834-1d0f8cefbec1/files/m9f5b1631e625c3dc0a76ed4cab4bd762#page=48) for the pointed-set convention (the combinatorial argument here only uses the model, not any geometry of F1-schemes). The n positive labels are the nonbase points; the pointed coproduct adds ranks and the smash product multiplies ranks. On an odd step the +1 is an extra **nonbase** atom; the basepoint has rank zero and is not that atom. One can perform the division by 2 as orbits of a fixed-point-free involution on the nonbase labels. For the even branch it acts on the original set; for the odd branch it acts on three copies plus the extra point.

There is no canonical choice of this involution compatible with all bijections of the bare pointed input. In the even branch on n≥4 labels it would have to be in the center of S_n, which is trivial. In the odd branch n≥3, the diagonal S_n action on the three copies plus the extra point has exactly one fixed point, the new atom; an equivariant involution must fix it. An ordering repairs both failures: form the ordered nonbase list and pair consecutive entries. Thus bare rank and unmarked symmetry do not give a new decreasing invariant; an address, pairing, or other retained structure is essential.

## 2. Two equal parity windows require equality or a height jump

For the shortcut map T, two seeds have the same next L parities iff they agree mod 2^L, by the [Bernstein–Lagarias binary coding](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) (also follows inductively since toggling bit j toggles the parity at time j). If one orbit has identical length-L parity windows at times i<j, then either T^i(x)=T^j(x) and the orbit is periodic thereafter, or
\[
|T^j(x)-T^i(x)|\ge2^L.
\]
In the second case its positive height has already exceeded 2^L. This also applies to repeated windows that do not overlap.

Let p(L) be the number of distinct length-L factors of the entire infinite parity word. In a nonperiodic positive orbit all times have distinct values. Pigeonhole among the first p(L)+1 windows therefore yields
\[
\max_{0\le j\le p(L)} T^j(x)>2^L.
\]
In particular p(L)≥ L/log₂(3/2)−O_x(1), since T^j(x)+1≤(3/2)^j(x+1), even without assuming a survivor. More precisely, if p(L)≤cL along infinitely many L, then limsup_j log₂(T^j(x))/j≥1/c. Thus any nonperiodic positive orbit of subexponential height growth must have p(L)/L→∞. This is a height-complexity tradeoff, not an assumption that the hypothetical parity words have low complexity.

For a partly repeated prefix there is an explicit residue bound. Suppose the prefix consists of a word U of length u followed by L bits of repetitions of a word V of length v. Write the official affine return for V as (3^b y+C)/2^v and its fixed rational point ξ=C/(2^v−3^b). Its denominator is odd; ξ has the parity itinerary V∞ in Z₂ since it lies in the unique residue class of V and maps to itself. If y=T^u(x), equality of the next L bits implies
\[
  2^L\mid (2^v-3^b)y-C.
\]
It is zero only for an actual cycle from y. In particular it cannot vanish if the motif expands, 3^b>2^v. Otherwise, in all nonzero cases,
\[
 x+1\ \ge\ \frac{2^L}{3^v(3/2)^u}.
\]
Indeed |2^v−3^b|≤3^v and C≤3^v by comparing with the all-odd word at input zero; y+1≤(3/2)^u(x+1). The statement applies to the least positive representative itself. So unbounded L−v log₂3−u log₂(3/2) along a single branch prohibits stabilization unless it contains a genuine cycle. This intentionally overlaps the earlier rational-height methods; the distinction here is the finite local certificate and the periodic-versus-height alternative for positive starts.

Examples: the prefix (110)^m has least positive representative 8^m−5. Every such prefix has all slopes ≥1 and hence infinite affine cap at that depth, yet its addresses tend to infinity. The motif 101 shares the terminal slope 9/8 and its residue is 8^m−7, but its first two steps give cap 1. These are two different ways to kill a branch: force the address to grow or make the cap too small.

## 3. The +1 debt is logarithmic in an orbit that does not repeat

For every positive orbit x_0=x, x_i=T^i(x), there is the exact identity
\[
 \log\frac{x_j}{x} = o_j\log3-j\log2
      +\sum_{\substack{i<j\\x_i\ \mathrm{odd}}}\log(1+1/(3x_i)).
\]
If the orbit repeats a value it becomes periodic; otherwise its values are all distinct. It can visit at most one odd multiple of 3: after the first odd step the new value is a unit mod 3, and even halvings preserve this condition until another odd step again yields a unit.

Now assume the nonperiodic branch survives above its initial height x for j steps. Its distinct odd inputs above x lie in the two progressions 1 and 5 mod 6, with at most one exception. In one progression the i-th smallest available input, starting with i=0, is at least x+6i. A reciprocal sum in that progression is at most 1/x+(1/6)log(1+6o_j/x) by the integral estimate for decreasing functions. Applying log(1+t)≤t on both progressions plus the one exception yields
\[
 \sum_{\substack{i<j\\x_i\ \mathrm{odd}}}\log(1+1/(3x_i))
 \ \le\ \frac1x+\frac19\log(1+6o_j/x).
\]
Thus a necessary condition at **every** time of a nonperiodic survivor is
\[
 j\log2-o_j\log3\ \le\ \frac1x+\frac19\log(1+6o_j/x).
\]
This is complementary to the earlier first-drop bound: it need not control the same quantity B_j, but it bounds the realized trajectory’s accumulated logarithmic error for arbitrarily late j. No statistics or equidistribution are used. The same general estimate with height floor 1 gives O(log(j+1)) for any nonperiodic positive orbit, even one not above its initial seed. Combining with the preceding complexity bound, if p(L)≤cL infinitely often, then limsup_j o_j/j≥(1+1/c)/log₂3. At c=1 this is impossible; for a genuinely subexponential candidate it is the required superlinear complexity that matters.

## 4. What remains

For a stabilized branch, using only symbolic frequencies or the residue address is still not sufficient. One path would be to force a deficit exceeding the displayed logarithmic wall on every stabilized nonperiodic branch. A different route would be to prove such branches have a low-complexity recurrence at odds with their height, then address periodic branches with the earlier modular return obstructions. We do not have either uniform recurrence theorem or uniform deficit. In particular one cannot apply the distinct-input debt estimate indefinitely to periodic cycles. The replay checks 2,040 periodically approximated charts and 111,352 unequal congruent orbit values; the arguments do not depend on these tests.
