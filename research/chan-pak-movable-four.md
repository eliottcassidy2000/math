# A movable four-vertex block and the exceptional primes

**FINITE-EXACT.** For every prime $1\,480\,781<p\le20\,000\,000$, both
$p$ and $7p$ have exact Chan–Pak witnesses on at most 26 vertices with
a movable **nonsingleton** strong block. Moving this block across the
cut preserves both summands individually and keeps both rooted ports
primitive and of content $G=1$. The two targets may use different
cores and numbers of singletons. The two final inputs need not be strong.
Their end cores and the output are strong.

The [earlier zero-fiber census](chan-pak-zero-fiber.md) already reaches
higher primes with unrestricted cuts. Here the extra test is an
internal factor of 5 that can switch sides. There is no assertion that
all unbounded prime arguments have a hit. The [paired sieve](chan-pak-paired-central-sieve.md)
produces many common rough answers asymptotically, with no primality
condition. Below we also show how to avoid its cubic cost for forgetting
marks when the end sizes are constrained.

## The transfer

Use cores of orders five through nine, strong and rooted, with
[port](chan-pak-prime-port-matching.md#a-port-and-a-scale) $(h,u)$ and
ordered two-slot count $K$ (allow empty slots). Retain
$$
 h>5,\qquad h\le u,\qquad
 \gcd(h,u)=\gcd(h,K)=1,\qquad 5\nmid uK.
$$
Take a second such core $(b,v)$ with $u<v$. For $s=0,1,2,3$ put
$$
 J_s=5hb+2^{6+s}uv .
$$
Use one copy of the [strong four-vertex block](chan-pak-exact-multiplicity.md)
with outgoing masks $(2,12,9,1)$ and counts $(5,32)$, and $s$ singletons
of counts $(1,2)$. Assign each arbitrarily to either core, appending by
ordinal sum and keeping its root. The first port coordinate multiplies
by the first count of every assigned block. The second coordinate and
$K$ both multiply by its second count. Consequently the ordinary
$hb+2uv$ join applied to the extended ports gives $J_s$ at $e=0$ under
every allocation. The two coprimality tests persist since first counts
are odd and $5\nmid uK$ on each side. This also implies $G=1$ by the
[content test](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).

There are $2(s+1)$ different ordered port pairs from one fixed oriented
core pair. The first height detects the side of the four-vertex block,
then the second coordinate recovers the number of left singletons.
The restriction at five is real. $J_s\equiv 2^{6+s}uv\bmod5$ is never
zero. We exclude multiples of five from the odd-target test.

## Recovering the marked edge from the unmarked tournament

**PROVED.** Consider the ordinal sum of a strong left core, a middle
of $m\ge2$ vertices and a strong right core. Reverse the arc from the
left root to the right root. Suppose each core has order in $[a,d]$,
where $a\ge2$ and $a+m+1>d$. The reversed arc is the unique arc whose
deletion gives a nonstrong digraph with first and last strong components
both of size at most $d$.

Indeed every middle vertex makes a directed triangle with the two roots.
Together with core strength this proves strength of the output.
Deleting the reversed arc leaves exactly the required ordered end
components. Deleting another arc outside the two cores leaves both
cores strong. Each middle vertex still receives from the left and sends
to the right, since the two cores have order at least two. Thus the
whole digraph remains strong. After deleting an internal left arc, the
right core, left root and all middle vertices remain in one strong
component. Every other vertex reaches this component through the
middle. So this last component has at least $a+m+1$ vertices. The
right deletion is symmetric, with the large component first.

Here $(a,d,m)=(5,9,5+s)$. The middle is the ordered list of the
assigned blocks around the extra sink of the join, with right-side
blocks taken in converse and reversed order. Each of the $s+2$
positions of the strong four-vertex component among the $s+1$
singletons can be achieved. Choose any singleton as sink and assign
the components before and after it to the corresponding cores.
In the restored ordinal sum, the ordered component sizes distinguish
these positions as well as $s$. The unique reversed arc identifies the
two rooted cores, hence both original ports after undoing the converse
on the right. Swapping the cores gives another $s+2$ outputs because
$u<v$. Thus if $W_s(N)$ counts distinct original core pairs with
$J_s=N$, there are at least
$$
                      \sum_{s=0}^3 2(s+2)W_s(N)
$$
nonisomorphic strong hosts. The bound counts unmarked tournaments.
For distinct final ordered port pairs an independent lower bound is
$2W_s(N)$ for each fixed $s$ by choosing the entire allocation on
the left and taking both core orders.

## The exceptional sets

The [enumerator](../04-computation/experiments/chan_pak_movable_four.cpp)
retains 500,491 different ports. The table gives certified lower bounds
on **nonisomorphic strong tournaments** for every prime from the
indicated start through 20,000,000. The parentheses record a minimizing
prime for the lower bound, including in the $7p$ column.

| Lower endpoint | $p$ | $7p$ |
|---:|---:|---:|
| 2,000,000 | 8 (2,245,759) | 300 (2,063,903) |
| 5,000,000 | 96 (5,414,699) | 764 (5,056,201) |
| 10,000,000 | 224 (10,068,431) | 1,476 (10,164,797) |
| 15,000,000 | 324 (15,264,311) | 1,990 (15,107,383) |

Among prime indices $23\le p\le20\,000\,000$, the first lane misses
26,028, last 1,480,781. The second misses 4,857, last 202,693.
Among odd indices in this range coprime to five, the last misses
are 3,000,459 and 428,637. These are misses of this library only.
For $s=0$ alone, the last prime misses are 1,739,197 and 219,889.
The minimum $W_0$ in the top half of the range is 37 for $p$ and
213 for $7p$ (subscript zero here counts movable singletons).

Run from the repository root with nauty installed.

```sh
c++ -std=c++17 -O3 -Wall -Wextra 04-computation/experiments/chan_pak_movable_four.cpp -o /tmp/cp-four
(for i in 5 6 7 8 9; do gentourng -cq "$i"; done) | /tmp/cp-four
```

The subset recurrence counts paths by their first vertex. For each
nonempty subset, multiply its count by the complementary path count
to accumulate $K$ (including the empty subset separately) and use only
starts at the root to accumulate $u$. For the sevenfold lane, the only
possible projective bucket mod seven is
$[b:v]=[-3\cdot2^{6+s}u:h]$, since $3$ inverts $5$ there. Both ports
are primitive. The ordinary lane tests all buckets. The counters
saturate at 65,535, above every reported minimum and without affecting
any zero test.
