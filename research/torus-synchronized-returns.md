# Exact sevenfold returns with a Fano average and a signed binary tree

**PROVED with FINITE-EXACT seeds.** For every odd integer $N$, prime
$p\ge5$ and nonnegative $i,j,k$, one can construct at least $10^j$
distinct positive integers $H$ with
$$
                 H\equiv N\pmod {2^i3^j(7p)^k}
$$
such that all the following are actual tournament Hamiltonian path counts.

* At each $X$ in the list
  $H,\ 2H\pm1,\ 4H\pm1,\ 4H\pm3$, realize
  $X,X+2,7X,7X+2$.
* There are also three parents $X_1,X_2,X_3$ averaging to $H$ **as
  integers**, whose residues form $H+\{1,2,4\}\bmod7$. Each parent
  has the same four realizations as a node of the list.

The same return word is used throughout one such collection. Different
small initial boards are allowed. All displayed counts use strong
tournaments. In particular the two boards for a successor pair need
not differ by a single arc. The paired statements for $X,7X$ also
give $3^a7^bX$ for all $a,b\ge0$ by ordinal sums with triangles and
[49-path boards](torus-odd-forest.md). These extra products can be
reducible.

**FINITE-EXACT.** Two three-block words with the **same** ternary
address $23\bmod27$ give different 52-digit primes. The common swap
that separates them preserves all these statements. Section 4 also
recovers all three prime misses from the [prime deficit theorem](torus-all-word-prime-deficit.md)
and their sevenfold multiples by a single alternative linear form.

**OPEN.** The construction does not force $H=N$ for an arbitrary
prescribed target. In fact we prove that a compatible infinite
sequence of short ternary blocks for any fixed integer target must
be aperiodic, with a bound on repetitions. There is no inference
from this construction to a proof of
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. Retain the slope as well as the count

The [binary graph](torus-free-binary-starts.md#4-exact-zeros-a-synchronized-ray-and-its-failure-boundary)
has a hostile example. Along an exact sevenfold family its two
slopes differ from proportionality by 14472. Even perfect agreement
at the empty word is then lost at every nonzero common positive
return. Worse, the index-16 restriction there prevents proportional
slopes at *any* pair of such starting addresses.

Instead work backwards from a desired pair $(L,D)$. For a tournament
with a named root let $h$ count directed Hamiltonian paths and $u$
count them after allowing every edge into that root, retaining all
other directions. Write $e$ for paths ending at the root and $g$
for paths after deleting it. Use the [two edits MK](torus-return-heights.md).
M adds a vertex beating only the old root and moves the root to the
new site. K adds a vertex beating only the current root. They send
$$
       (h,e,u,g)\longmapsto(h+2u,h,h+2u,h).
$$
On the resulting plane a board is specified by its count $L=h+2u$
and scale $D=3L-h$. A positive return means a physical word whose
action on this plane is $(L,D)\mapsto(L+bD,qD)$, leaving the
coefficient of $L$ equal to one. This criterion is checked by
applying the word to the two basis vectors in the
[register calculation](../04-computation/experiments/torus_return_heights.py).
Only the MK-ending words of the earlier construction are used.
They preserve strong connectivity on our inputs.

Here is the inverse to use before the edits. For $f=1,7$ and
$r=0,2$ ask for the four rooted pairs
$$
             \boxed{(h,u)=(f(3L-D)+3r,\ f(D/2-L)-r).}       \tag{1}
$$
After MK they give $(fL+r,fD)$. Thus **every** common positive
return gives counts $f(L+bD)+r$, exactly. This separates the
scaling by seven from the displacement by two. On the input
coordinates the offset is $(6,-2)$ even on the sevenfold side.

Use these four rows of seeds. Each pair in a row has all four
inputs (1). The three pairs on the right are the parents.

| $(L,D)$ | first | second | third |
|---|---|---|---|
| $(339,914)$ | $(403,1082)$ | $(439,1180)$ | $(175,480)$ |
| $(349,946)$ | $(329,890)$ | $(365,988)$ | $(353,960)$ |
| $(445,1202)$ | $(537,1440)$ | $(167,474)$ | $(631,1692)$ |
| $(691,1858)$ | $(587,1578)$ | $(595,1592)$ | $(891,2404)$ |

Both coordinates average exactly. In every row the three differences
of the first coordinate from $L$ are $1,2,4\bmod7$, respectively.
All three differences from $D$ are zero modulo seven. This proves
the average and Fano difference property for every $b$.

For each first-column entry we also realize (1) for
$$
                 (2^a L+v,2^a D),\qquad
 0\le a\le2,\quad v=1-2^a,3-2^a,\dots,2^a-1.
$$
These affine operations commute with the first-coordinate readout.
For example the signed children always give
$2L\pm1+2bD=2(L+bD)\pm1$. Their sevenfold copies have displacement
$\pm7$ from twice the sevenfold parent. This is an implementation
on the selected addresses of the [forest recursion](torus-odd-forest.md).
It does not require deleting or inserting a single vertex.

**Certificate.** The [40 rows](../04-computation/experiments/torus_sync_boards.txt)
come in groups of ten, seven tree nodes in preorder followed by
three parents. Each begins with $L,D$ and then four pairs of a
tournament word and its root, in order $(1,0),(1,2),(7,0),(7,2)$.
A one in lexicographic pair order means $a\to b$ for $a<b$, starting
at vertex zero. We searched small rooted tournaments and extended
some nine-vertex tournaments by a new root with prescribed wins.
The checker counts all 160 input profiles by subset recursion,
tests the actual MK extensions for strong connectivity and checks
the equations. Each input has at most ten vertices. No enumeration
completeness is required.

## 2. Any prescribed local class with synchronized returns

The first-column numbers cover both odd classes modulo four twice.
In each class the scales have gcd two, every scale is twice an odd
number and each is coprime to 21. Choose a row with $L\equiv N\bmod4$
and $p\nmid D$. Thus
$$
              2Dz\equiv N-L\pmod{2^i3^j(7p)^k}
$$
is solvable. Apply [the return construction, §4](torus-return-digits.md#4-simultaneous-congruences-and-physical-multiplicity)
with total sign positive, normalized coefficient $z=b/2$, and no
auxiliary primes. It first selects binary digits, then $j$ ternary
digits using a multiplier prime to $7p$, then a swap correction
modulo $(7p)^k$. There are ten options at every ternary digit.
The prefixes distinguish the $10^j$ resulting coefficients even
with different correction tails. This proves the assertion. The
sign condition is important because a negative return would also
reverse the displacement by two.

If the desired modulus has only small exponents one can still use
extra ternary digits by first strengthening the congruence.
Increasing precision can change the word. In particular $H=N+eM$
and the sevenfold value is now $7N+7eM$ for the **same** $e$,
where $M$ is the chosen modulus. Exactly one integer error remains.

## 3. Prime examples at the actual ternary step

Use the short [ABBJJ alphabet](torus-return-digits.md#2-a-thirty-way-ternary-step).
For a permutation $w$ let $a(w)=b_w/2$, with common scale
$Q=25366448111847648$. If $A_j=\sum_{i<j}a(w_i)Q^i$ then
$H_j=L+2D A_j$. The first chronological word gives the least
significant digit. There are 30 distinct digits and $v_3(Q)=1$.

Take $(L,D)=(349,946)$. For each row use the displayed blocks,
then interchange the indicated first two letters of a block from
BA to AB. The original count is $P$.

| chronological blocks | swap at block counting from 0 | $A_3\bmod27$ before and after |
|---|---:|---|
| BAJJB AJBJB JBBAJ | 0 | 8 and 2 |
| AJBBJ JJBBA BAJJB | 2 | 23 and 23 |

In the first row
$$
 P=5697739831517189859666215936300430616884967734751721.
$$
Both $P$ and $P+39732$ are prime. In the second row
$$
 \begin{aligned}
 P&=5718561961490502392663766664218634295245383494380421,\\
 P+39732 Q^2&=5718561961490527958484966237219047336700739451190149 .
 \end{aligned}
$$
Again both are prime. Each swap changes $H$ by $42D Q^i$ and $7H$
by seven times this amount. At the last site the normalized difference
$21Q^2$ is zero modulo 27. This is a pair of exact prime counts in
the **same** prescribed three-digit class. There are 1000 words in
that class, with no assertion that more than these two give primes.

At all four primes the three actual parents are
$$
          329+890b,\qquad365+988b,\qquad353+960b ,
$$
where $b=2A_3$. Their residues modulo seven are $0,1,3$ because
$7\mid b$. Section 1 gives their exact arithmetic average, sevenfold
values and successors. The maximum tournament order in these
examples is $10+2+3\cdot50=162$.

The [primality certificates](../04-computation/experiments/torus_sync_primes.txt)
list the number $p$, a base and the distinct prime divisors of $p-1$.
The replay removes every factor, checking completeness, and verifies
that the base has order $p-1$ modulo $p$. This forces primality by
the size of the unit group. It recurses to trial division below or
at 20000. The finite search used probable-prime tests for screening
only. The replay uses integer arithmetic throughout.

## 4. Recovering the targets missed by all sixteen letters

To escape the [one-address obstruction](torus-all-word-prime-deficit.md#1-exact-small-failures),
use a second tournament as a free input. In the
[one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale),
two rooted pairs $(a,c),(h,u)$ yield $ah+2cu$. Indeed append a
sink to the left block, take the converse of the right block, point
all cross edges forward and reverse only the one joining the roots.
No old spanning path ends its left part at the root. New paths split
at the reversed edge and give the two independent ordered path covers.
The new sink doubles the left cover count.

Use the fixed left pairs $(11,100),(77,700)$. Thus for **every**
realized right pair the same right board supplies
$$
                     H=11h+200u,\qquad 7H .
$$
The three previously failed prime targets have $e=0$ here.

| $H$ | $7H$ | $h$ | $u$ |
|---:|---:|---:|---:|
| 596159 | 4173113 | 1469 | 2900 |
| 742559 | 5197913 | 2069 | 3599 |
| 831647 | 5821529 | 1677 | 4066 |

The replay expands all six joins and independently counts the
Hamiltonian paths on each by forward subset recursion. These examples
test the scope of the failure theorem. They use a different family
from the synchronized returns.

This suggests a smaller inverse problem for the prime and septuple
targets together. Solve $u\equiv 200^{-1}N\bmod11$ and look at
$$
             N/211\le u<N/200,\qquad h=(N-200u)/11 .
$$
These give all formal solutions with $1\le h\le u$. For odd $N$ the
numerator forces $h$ odd. There are $N/42200+O(1)$ candidates. To
realize $N$ in this join one needs at least one actual rooted pair
on that list. For a prime $N>211$ any candidate already has
$\gcd(h,u)=1$. The two-coordinate
[primitive port growth result](chan-pak-primitive-port-growth.md)
supplies many pairs in sectors but does not guarantee this line.
Even the smallest bound $H\ge211$ shows why small exceptions to this
particular constructor need separate boards.

## 5. Nested ternary choices and unbounded integer error

The useful distinction in Manvir Jaswal's supplied manuscript
*The Mandelbrot set is locally connected*
(21 December 2026, Proposition 4.3, §5.4 and §8) is between
shrinking nested sets and finding definite gaps at controlled
scales. We use this as a question about finite alphabets. No
Mandelbrot theorem or claimed proof is needed or independently
certified here.

Stay with a single one of our four seeds and **short blocks only**.
Set $\mathcal A=\{a(w)\}$ and write $a_-,a_+$ for its extremes.
The checker gives
$$
 a_-=4612954482341821,\quad a_+=4697487816077798,\quad
 \min_{a\ne a'}|a-a'|=21,\qquad
 W=(a_+-a_-)/(Q-1)<1/250.
$$
In the real coding $\sum_{i\ge0}a_i/Q^{i+1}$ a prefix of length $j$
leaves an interval of length $WQ^{-j}$. Two distinct next choices
leave intervals separated by at least $(21-W)Q^{-j-1}$. Thus
nested prefixes determine one real point and there are gaps at
every level. If we also prescribe a compatible ternary target,
there are exactly ten children at each node. This gives real
Hausdorff dimension $\log(10)/\log Q$ on that restricted coding.
Indeed the $10^j$ intervals give the upper bound. Giving them equal
mass, an interval of length between $Q^{-j-1}$ and $Q^{-j}$
meets at most one level-$j$ interval and has mass at most $10^{-j}$.
This gives the lower bound by summing over covers.

There is a crucial reversal. The normalized physical height is
$$
            z_j=\frac{H_j-L}{2D Q^j}=\frac{A_j}{Q^j},
            \qquad z_{j+1}=\frac{z_j+a_j}{Q}.
$$
This reads the same digits **last first**. The individual maps
are contractions. Convergence of $z_j$ would force $a_j=Qz_{j+1}-z_j$
to converge, hence to be eventually constant.

**No eventual period for an integer target.** Fix any integer $N$.
Every infinite path with $H_j\equiv N\bmod3^j$ for all $j$ has
no eventually periodic tail. More precisely if a prefix of length
$r$ is followed by $m$ copies of a word of length $\ell>0$, then
$$
 3^{r+m\ell}
 \ \le\ (|N-L|+4D) Q^{r+\ell}.                                \tag{2}
$$
Let $B=\sum_{i<\ell}a_{r+i}Q^i$. Then $3^{r+m\ell}$ divides
$$
        (Q^\ell-1)(N-L-2DA_r)+2D Q^r B.
$$
This follows from the geometric sum and $3\mid Q$. The expression
cannot vanish. Otherwise $Q^\ell-1\mid2DB$ because it is coprime to
$Q$. The fraction $B/(Q^\ell-1)$ is strictly between zero and one.
Its leading base-$Q$ digit is $a_{r+\ell-1}$, seen by repeating the
block in reverse order. Yet for every one of the four scales the
finite test gives
$$
       \{\lfloor Qk/(2D)\rfloor:0\le k\le2D\}
           \cap\mathcal A=\varnothing .
$$
The nonzero integer is bounded in absolute value by the right side
of (2), proving the claim.

The physical sequence therefore cannot converge, despite the
shrinking intervals in chronological order. In fact there are
infinitely many adjacent changes of size at least $20/Q$ in $z_j$.
Indeed $0\le z_j<1$, so $Q(z_{j+1}-z_j)=a_j-a_{j-1}+z_j-z_{j-1}$
has absolute value greater than 20 whenever consecutive digits differ.
Meanwhile the quotient $(H_j-N)/3^j$ eventually grows on the order
of $(Q/3)^j$. For finite success one must **stop** at a height equal
to the target. Our prime witnesses stop after three blocks. The
infinite lifting statement cannot supply that stopping rule.

**Replay.** Run
`python3 -B 04-computation/experiments/torus_synchronized_returns.py`
from the repository root. The [checker](../04-computation/experiments/torus_synchronized_returns.py)
and [output](../04-computation/experiments/torus_synchronized_returns.txt)
include the full depth-three residue histogram check, both kinds of
swaps and the four finite grid tests. No numerical sample is used to
infer a uniform identity.
