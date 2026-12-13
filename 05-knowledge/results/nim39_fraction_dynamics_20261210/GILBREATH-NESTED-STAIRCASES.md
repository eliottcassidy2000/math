# The orange staircases and the red wall

**OPEN for the infinite prime sequence.** Let $q_0=3,q_1=5,\ldots$ list the odd primes. Use the coordinates of the picture, with $x=0$ at the gap $3\to5$ and $t=0$ on the gap row. Write
$$
 A(0,x)=(q_{x+1}-q_x)/2,\qquad A(t+1,x)=|A(t,x)-A(t,x+1)|.
$$
The raw value is $2A$. Black and white mean $A=0,1$ and orange means $A\ge2$. Start the red column at one. Its next entry while it is one is $|1-2A(t,0)|$, equal to one exactly for $A(t,0)\le1$. Thus Gilbreath asks for orange to avoid $x=0$.

The proposal is a **growing** protected region. I take the outer diagram to be the union of its finite truncations. There is no last prime. The two concrete conjectures are
$$
 \begin{array}{ll}
 \text{unit slope} & A(t,x)\ge2\ \Longrightarrow\ x>t,\\
 \text{sharp candidate} & A(t,x)\ge2\ \Longrightarrow\ x>0,\quad x\ge3t .
 \end{array}
$$
The second says a row at depth $t>0$ begins with at least $3t$ binary cells. This implies the first, which implies Gilbreath. The converses fail on positive tapes. The tape $1,2,4,3,3,\ldots$ protects the wall but has an orange at $(1,1)$. The tape $1,2,1,3,2,2,\ldots$ has a single depth-one orange at $(2,1)$ and a binary depth-two row. It obeys the first and breaks the second. Both claims concern the anchored sequence. Horizontal translations can put arbitrarily large heights at the origin of any fixed row. [Prime blocks and the previous hostile extension](GILBREATH-FIGURATE-PRIME-CHAMBERS.md)

![Optimal top-attached staircases, with the two sharp contacts enlarged](gilbreath-staircases.png)

## Each small staircase has a top interval

Associate a cell with the half-open interval $[x,x+t+1)$ of top gaps. A piece with base $[a,b)$ consists of **all** cells whose intervals it contains. Thus its rows start at $a$, have lengths $b-a,b-a-1,\ldots,1$, and end at $b-1-t$. These are the requested down-left steps. Its deepest cell is $(a,b-a-1)$. It fits either outer diagram exactly when that cell does. A piece may cover binary holes. The union obtained by closing every orange interval under taking subintervals is the smallest possible union of pieces. Its uniquely determined maximal generators are exactly the inclusion-maximal orange intervals. This is an order ideal of intervals, which also yields the [endpoint tournament](GILBREATH-STAIRCASE-TOURNAMENT.md).

A physical source has a different geometry. Backtracking an orange cell through its larger parent picks one source among the top inputs. Completing that source's entire *forward* triangle can introduce cells that never attain orange. The two contacts $(21,7),(24,8)$ have the **same** source, the gap $113\to127$ at column 28. One path turns. Filling the whole source triangle would also include $(20,8)$, beyond the sharper line. That cell is binary. This is why taking the triangular pieces **above the actual cells** matters. [Independent source-tracking computation through primes below 200 million](../../../research/gilbreath_opposite_staircases_causal_source_exception_20261213.md)

## The photograph has an exact optimization problem

**FINITE-EXACT.** All 505 orange cells of the [159 by 50 rectangle](GILBREATH-PHOTO-INVERSE.md) have 65 maximal generators. The smallest union has 946 cells. The total area of those 65 pieces counted with multiplicity is 1,856. Their rightmost required top input is column 165, seven steps past the photographed top row. The counts here include those required inputs. The [159-gap triangle](GILBREATH-STAIRCASE-TOURNAMENT.md) uses a different right boundary and has 489 orange cells.

| Outer constraint | Fewest pieces | Least sum of piece areas | Fewest pieces at that area |
|---|---:|---:|---:|
| $x>t$ | 8 | 1,198 | 35 |
| $x>0,\ x\ge3t$ | 18 | 1,273 | 38 |

For the first minimum one can use bases $[2,3),[4,5),[6,10),[10,17),[17,31),[24,48),[42,83),[83,166)$. For the two minimum-area solutions in the figure, the only change is to replace $[21,33)$ by $[21,29),[22,30),[23,31),[24,33)$. The area changes by $3\cdot36+45-78=75$. All four of the latter intervals are actual maximal orange witnesses. Under the sharper line no two of the four can share a piece.

**PROVED, including fractional covers.** List the maximal intervals in order of increasing left endpoint as $[a_j,b_j)$ for $1\le j\le m$. Their right endpoints increase strictly too. Let $C$ be unit cost or triangular area. For admissible bases put
$$
 D_0=0,\qquad D_j=\min_{1\le i\le j,\ [a_i,b_j)\ {\rm allowed}}
       \big(D_{i-1}+C([a_i,b_j))\big).
$$
These are minimum costs for the first $j$ targets. A piece covering target $j$ covers a consecutive block of these targets, say $i$ through $j$, and can be shortened to their span. The remaining pieces cover every earlier target. Conversely every displayed choice constructs a cover. This proves the recursion, including when different pieces overlap. The differences $D_j-D_{j-1}$ are nonnegative prices on the targets. Their sum over the block covered by any piece is at most its cost, by the same recurrence and monotonicity of cost. Thus even allowing fractional weights on all pieces cannot beat $D_m$. For unit cost the positive prices pick a largest set of pairwise incompatible witnesses. The [checker](gilbreath_nested_staircases.py) constructs both sides of these bounds.

## What the published computation actually implies

**CITED computation plus finite-exact interpolation.** Every orange cell with $x+t\le346\,065\,536\,836$ satisfies all three bounds
$$
 x\ge3t,\qquad x\ge 2+\tfrac{19}{7}t,\qquad t<(\log q_x)^2.
$$
The logarithm is natural. The two contacts with the first line are exactly $(21,7)$ and $(24,8)$, both raw four. The second line uses the largest intercept permitted at depth zero, with its slope forced by $(21,7)$. A steeper line through the origin already fails by the prefix ending at 149. The log-square line is a finite bound. Its continuation to infinity is a separate conjecture.

Here is the transfer, using the reported $G$ values rather than merely the leading-one record. Let $P_j=\pi(10^j)$ and $K_j=G(P_j)$ from [Odlyzko, Table 2, printed p. 9](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf#page=2). His $d_{t+1}(x+2)$ is $2A(t,x)$. Row $K_j-1$ in the present coordinates is binary through at least column $P_j-3$. Binary absorption therefore bounds any orange with $x+t\le P_j-3$ by $t\le K_j-2$. On $P_{j-1}-3<x+t\le P_j-3$ we consequently have $x\ge P_{j-1}-K_j$. For $4\le j\le13$ these lower bounds on $x$ and upper bounds on $t$ suffice for all three inequalities, using $q_x\ge3x+1$ by the wheel modulo six. The initial range uses just the primes through 997. The checker bounds each logarithm from below with rational partial sums of the positive series for $2\,\mathrm{atanh}$ after extracting a power of two. It does not rerun the historical sieve. Odlyzko discusses the reliability of the table and a corrected computing error on [printed p. 6](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf#page=5).

## A reduction for the infinite diagram

**PROVED for the actual primes.** Here are complementary constraints on opposite sides of the diagram.

* Near the top, a fraction tending to one of primes in $[X,2X]$ start an entirely orange triangle of side asymptotic to $\log\log X/\log\log\log X$. All the heights in each such triangle are distinct. A sieve argument freezes every prime position except one endpoint, where each absolute fold has at most two inverse branches. The result also gives an area lower bound for any top-attached cover. [Growing triangles and robust height comparisons](GILBREATH-ORANGE-DENSITY.md)
* Near the left edge, suppose a depth-$n-1$ cell with $x\le n^{1-\delta}$ is orange. On **every** row through $n^{1/2-\epsilon}$ of its cone some raw value is at least **six**, for any fixed positive $\delta,\epsilon<1/2$ and all sufficiently large $n$. A prime-square term in the logarithmic derivative of a Dirichlet series forces discrepancy from every constant slope in the prime signs modulo four. This excludes a short parity period, so a cut of heights $0,1,2$ in half-units would already suffice to protect the apex. [Near-square-root depth proof](GILBREATH-PRIME-RACE.md)
* Across the whole proposed wedge, put $N=x+t+1$. Any violation of $x\ge3t$ has $t+1>N/4$. In such a cone the same six-or-larger conclusion holds through $B=\lfloor\exp(c\sqrt{\log N}/\log\log N)\rfloor$ for some $c>0$, by a short-interval prime race. Through a smaller superpolylogarithmic depth there are $\gg_\epsilon N^{5/6-\epsilon}$ disjoint witnesses to the presence of both parities. The count concerns parity, not the number of sixes. [Short intervals, disjoint witnesses and the Collatz model](GILBREATH-STAIRCASE-COLLATZ.md)

**One path and one obstruction at each height.** Write $B$ for either available depth bound. Choose a site of half-height at least three on row $B$ and backtrack its larger parent. This gives one uninterrupted chain of sixes or larger from the top through $B$. Consequently an irregular cut intersecting every possible such path is sufficient if it is bounded by two in half-units. A horizontal cut is just one option. The original apex need not lie on that particular chain.

One can weaken the cut condition further. At any row $r\le B$ let $H$ be the maximum in that cone. For $3\le d\le H$ let $L_d$ be the longest contiguous block with letters in $\{0,d\}$ attaining $d$ in any row from $r$ through $B$, with zero for an absent block. Orange at the final apex requires
$$
 B-r+1\le \sum_{d=3}^{H}L_d.
$$
Indeed the row maximum is nonincreasing. Each height $d$ occurs as the maximum in one consecutive stretch, possibly empty. If the stretch lasts $s$ rows, the last occurrence of that maximum has $s$ ancestors on the stretch's first row, all in $\{0,d\}$ by maximum rigidity. This proves the bound. In particular if the cap is three, a single run of length at least $B-r+1$ on row $r$ is necessary. The prime-race input is what eliminates the entire height-two term in this accounting. Compare the [general tower mechanism of Chase, Hunter and Tao](https://arxiv.org/pdf/2607.08712#page=15).

**OPEN.** An upper bound making that sum too small for every sufficiently large candidate cone, or an appropriate cut on each, would settle the eventual slope. A fully explicit starting point and the finite head would then be needed for an all-depth proof. Parity alone cannot supply such an estimate. An arbitrary tape and the tape obtained by adding two to its first half-gap have identical full parity arrays. For instance the constant tape one is safe and its edited version has a permanent two at the left from depth one.

## How the two encodings fit together

The tournament on ordered prime endpoints records which intervals lie in the smallest cover. Its ordered outdegrees recover the whole cover. A second measurement, the amount by which each adjacent height drops, corrects the parity-only test exactly. With the boundary parity fixed, filling the remaining diagram by sums gives the largest possible protected tape. The unit-slope maximum is $F_{k+2}$ at top index $k$. Prescribing the parity of the halved Collatz cycle $10$ changes it to $F_{k+1}$. The standard $100$ cycle gives a different rational generating function. [Exact margin identity, Fibonacci bounds and tournament decoder](GILBREATH-STAIRCASE-TOURNAMENT.md)

The first exterior cell on each successive right diagonal gives a single bit of a two-adic Collatz itinerary. On prime inputs even a constant-coefficient binary recurrence matching the first $n$ of these bits needs at least $(1/4-o(1))\log_2 n$ memory positions for the unit line and $(1/8-o(1))\log_2 n$ for the sharper line. In particular the encoded orbits never repeat. The arithmetic proof transports a recurrence through the regular scan to a spatial recurrence and then to a forbidden prime-race period. This extends the [vertical Shiu argument](../../../research/shannon_gilbreath_shiu_vertical_dyadic_impulses_20261213.md) and [finite Hankel test](../../../research/hardy_gilbreath_prime_wall_finite_affine_rank_20261213.md) to moving boundaries with a quantitative bound. [Proof for any regular scan](GILBREATH-PRIME-RACE.md)

**Reproduction.** From this directory run `python3 -B gilbreath_nested_staircases.py` for the optimization, exhaustive tiny controls and the interpolation inequalities, and `python3 -B plot_gilbreath_staircases.py` with Matplotlib and NumPy for the figure. The [stored palette and decoder](GILBREATH-PHOTO-INVERSE.md) give the input data. The tournament and Collatz notes include their own independent replay commands.
