# An exact interval from four six-vertex tournaments

**PROVED with a finite alphabet.** Write $(g,f,P,Q,S,T,E)$ for the
[ordinal profile](chan-pak-adaptive-gap.md#1-opening-the-chain-without-changing-the-third-reading)
and $h=g+P-S-E$. For every $r\ge15$ there are ordinary tournaments
made of $r$ strong six-vertex components with
$$
 (g,f)=(29^r,320^r)
$$
and one fixed $P,Q,S,T$ for which the set of attainable $h$ is **exactly**
$$
 h_{\min}+2\cdot29^{r-2}\,[0,58(r-14)-1]_{\mathbb Z}.             \tag{1}
$$
Here the equality includes *all* ordinary tournaments with strong
components of size at most six and these six profile coordinates.
One fixed contact set with no adjacent ones realizes the whole interval,
so weight and Nim sum are constant. The ordinary internal arcs vary.

The spacing is forced by the
[determinant](chan-pak-recursive-interval.md#8-an-integer-obstruction-from-the-determinant).
At any fixed $P,Q$ with these products and the same component bound,
the span in units of this spacing is at most $58r$. Thus (1) attains
the leading constant even with a completely filled interval. Section 3
places an interval of this length at almost every prescribed $P=x$ if
chain separators are allowed. Neither statement chooses its starting height.

## 1. The entire inverse at these products

**FINITE-EXACT.** The only strong components of order at most six with
path count a power of 29 are singletons and the following four boards,
written as bit rows in zero-based vertex order. All four have $(g,f)=(29,320)$.

| board | outgoing masks |
|---|---|
| A | 38,60,24,49,33,4 |
| B | 54,44,24,49,34,4 |
| C | 54,44,56,17,34,8 |
| D | 42,28,57,48,33,2 |

The products therefore force $r$ such boards and no other components.
For fixed $P,Q$, each of the two digit sequences $p_i,q_i$ is unique.
Read $P$ from the right modulo 320, dividing by the unit $29^{r-1}$
modulo 320 to recover the last $p_i\in[0,319]$. Subtract its contribution
and divide by 320. Read $Q$ symmetrically from the left. Reject a nonzero
final remainder or an absent digit pair.

Of the 240 distinct digit pairs, all but four determine $S,T,E$ uniquely.
Every pair determines contact weight. Here are all variable cases.
The last column gives a board and contact mask for each option.

| $(p_i,q_i)$ | $(S_i,T_i,E_i)$ | realizations |
|---|---|---|
| 93,198 | (9,20,18) or (9,20,22) | A24, B18 |
| 198,93 | (20,9,112) or (20,9,116) | A39, B45 |
| 129,162 | (11,16,34) or (13,18,34) | C26, D19 |
| 162,129 | (16,11,62) or (18,13,62) | D44, C37 |

**PROVED.** In normalized units $U=2\cdot29^{r-2}$ for $r\ge2$,
changing a single tile from the first option to the second has effect
$$
    \Delta h/U=
    \begin{cases}
       -58 & \text{in either of the first two rows},\\
       S_{i-1}+T_{i+1}-29 & \text{in either of the last two rows}.
    \end{cases}                                               \tag{2}
$$
Use $S_0=T_{r+1}=0$. Indeed the varying terms of $h$ are
$$
 -29^{r-1}\sum_i (S_i+E_i)+29^{r-2}\sum_{i<r} S_i T_{i+1},
$$
by the ordinal product formula. This proves the span bound by changing
one site at a time. It also gives an exact completion algorithm for any
inverse query. Accumulate the displayed sum from the left, carrying only
the last local $S_i$ alongside its possible partial sums. Filter $T_1,S_r$
at the ends if prescribed. After subtracting a reference and scaling, there
are $O(r)$ possible sums per stage by the same bound, hence $O(r^2)$
set updates with bounded branching. Predecessors recover a witness.

## 2. Every remainder in a block of fifteen

Take eight fixed tiles in the following order, putting one copy of
the third row of the table between each two successive tiles.

| tile | B1 | D2 | C16 | D0 | B52 | B52 | B4 | D20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $S_i$ | 2 | 3 | 4 | 0 | 21 | 21 | 5 | 8 |
| $T_i$ | 18 | 26 | 24 | 29 | 21 | 21 | 27 | 14 |

None of these eight tiles has a variable profile at its digit pair.
Formula (2) now gives seven independent increments
$$
                -1,-2,4,-8,13,19,-10 .
$$
They realize exactly $[-21,36]_{\mathbb Z}$. Their absolute values sum
to 57 and each is at most one plus the preceding sum of absolute values.
This gives all 58 remainders. Append $r-15$ copies of the first row,
each worth $-58$. The translates meet end to end, proving (1) and giving
a direct target decoder by quotient and remainder. To keep contacts
fixed, relabel each local realization of weight $k$ onto the first $k$
odd positions among $1,\ldots,6$. Here $k\le3$ throughout. This fixes the
contact set before any choice of internal arcs. Each component ends with
a zero and the first component starts with a one. The attachment of
[adaptive gap](chan-pak-adaptive-gap.md) thus gives strong hosts.
The gaps are fixed and each endpoint step is multiplied by its own
terminal coefficient $\alpha+\beta$.

## 3. Almost every prescribed gap multiplier

**PROVED.** There are $c,\delta>0$ such that for all sufficiently large
$X$, outside $O(X^{1-\delta})$ integers $x\in[X,2X)$, simultaneously
for all $15\le r\le c\log_2 X$ there is an interval as long as (1)
with $P=x$, the same spacing and $O(\log X)$ sites. Here we use
additional singleton chains. Within each interval $g,f,Q,S,T$ and the
entire contact set are fixed. The extra chains need not be legal.
We assert containment for this family. Other placements may add heights.

The mixed radix 320 requires a change to the
[reverse decoder](chan-pak-recursive-interval.md#9-actual-minimum-steps-at-almost-every-prescribed-gap).
Let $n=\lfloor\log_2 X\rfloor$, $m=\lfloor n/1000\rfloor$ and
$c=2^{-24}$. Starting with $y=x$ and $j=r$ unplaced sixes, take a
compulsory final singleton. Generally consuming $b$ binary sites
from the right replaces $y$ by
$$
       (y-29^j d)/2^b,\qquad d=29^{-j}y\bmod 2^b .
$$
First seek the fifteen-tile block in at most $m$ trials, then the
$r-15$ individual first-row tiles in at most another $m$ trials total.
For a desired block of $k=15$ or $1$ tiles and digit $p_B$, do the following.

1. Consume $3k$ binary sites, obtaining $y'$.
2. Test $y'\equiv 29^{j-k}p_B\pmod {320^k}$. On success replace $y$ by
   $(y'-29^{j-k}p_B)/320^k$ and decrease $j$ by $k$.
3. On failure consume another $6k$ binary sites from $y'$ and keep $j$.

Consider uniform residues of $x$ modulo
$2^{1+144m}5^{16m}$, conditioning first on the power of five.
At every trial $y\bmod5^k$ is known. Only successes spend five-adic
precision, and the stated budget suffices. The unused binary digits are
uniform even conditional on all consumed digits. Indeed a variation by
a multiple of the consumed binary radix is transformed, on the remaining
binary digits, by division by that radix and an odd unit. Equivalently,
at fixed initial residue modulo $5^{16m}$ and consumed binary digits,
the remaining input step divided by all consumed radices is odd.

The first $3k$ fresh bits therefore choose $d$ uniformly. At least one
$d$ makes the test true modulo $5^k$, since $2^{3k}\ge5^k$ and 29 is
a unit there. Then the next $6k$ bits pass the binary test with probability
$2^{-6k}$. Each trial consumes exactly $9k$ bits and succeeds with
conditional probability at least $2^{-9k}$. The first quota fails with
probability at most $(1-2^{-135})^m$. The second dominates independent
Bernoulli trials of parameter $2^{-9}$ up to stopping, and its quota
is below half the mean eventually. Both failure estimates are
$2^{-\Omega(n)}$, with a very small absolute exponent. The uniform-residue
error on the integer band is also exponentially small in $n$, since the
modulus is less than $2^{0.19n}$ eventually. Sum over $O(n)$ choices of $r$.

At completion $x=Dy+P_{\rm suffix}$ with $0\le P_{\rm suffix}<D$
and $D$ the product of consumed radices, at most the modulus above.
The residual $y$ is positive. Its binary chain begins with a contact.
The fifteen-tile block has fixed boundary data and each further switch
changes only $E$. Hence inserting the chains preserves every increment
in (2) used in §2, since their $g$ equals one. This proves the assertion.

## 4. What adjacent switches do on their own

Use only rows three and four, indexed by $w_i=0,1$, respectively.
Let $z_i$ pick the first or second resolution, pinning $z_1=z_r=0$.
Then $S_i=11+5w_i+2z_i$ and $T_i=16-5w_i+2z_i$. The normalized change
from the all-zero choice is
$$
        5\sum_{1<i<r}(w_{i-1}-w_{i+1})z_i-2\,\#\text{runs of ones in }z .
$$
This is (2) with the adjacent products retained. For $r=4n+2$ take
$w=(0110)^n01$. The differences are $(-1,1,1,-1)^n$.
For $n\ge3$ the attainable set is $[-12n-2,8n]_{\mathbb Z}$ with only
the following holes, specified by distances from its ends.

| left | right |
|---|---|
| 1,2,3,4,6,9,11 | 1,2,3,4,6,7,9,11,14,19 |

This span $20n+2$ is sharp among these two rows with pinned ends.
At nonzero differences, extremizers must choose opposite bits, since
changing a bit affects the run count by at most one. If there are $a$
zero differences, the run counts differ by at most $a+1$. Indeed change
at most $a$ internal bits to make the two strings complementary on the
interior, where counts of one-runs and zero-runs differ by at most one.
Thus the span is at most $5(4n-a)+2(a+1)$.

For the hole calculation carry sets $I,J$ ending in bits zero and one.
Starting from $(\{0\},\varnothing)$, one difference $d$ updates them to
$$
       (I\cup J,\ (I+5d-2)\cup(J+5d)).
$$
The following table specifies the intervals and deleted distances after
$n$ periods. A direct iteration gives the base case $n=3$.

| set | ends | left | right |
|---|---|---|---|
| $I$ | $-12n+5,8n$ | 1,2,4,6,9,14 | 1,2,3,4,6,7,9,11,14,19 |
| $J$ | $-12n-2,8n-5$ | 1,2,3,4,6,9,11,14 | 1,2,3,4,6,9,11,14 |

Checking $3\to4$ proves the induction. Every translate in a four-step
update shifts by between $-12$ and $8$. Both input sets contain
$[-16,4]$ at $n=3$, so all their translated solid interiors share $-8$.
For increasing $n$ the left fringes move left by 12 and the right
fringes right by 8, with no interference. The same reasoning gives
the stated union $I\cup J$.

**Reproduction.** Run
`python3 -B 04-computation/experiments/chan_pak_six_29.py`.
The checker builds all unlabeled tournaments through order six by extending
smaller representatives and minimizing over score ties. It checks every
mask, the full remainder interval, the interaction formula on short words
and the finite induction.
