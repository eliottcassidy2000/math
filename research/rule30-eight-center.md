# The Rule 30 center through 8,388,608 ticks, split eight ways recursively

**FINITE-EXACT.** The time-zero bit is the single black seed. For
\(0\le t<2^{23}\) let \(c_t\) be site zero under
\(x'_j=x_{j-1}\oplus(x_j\lor x_{j+1})\). There are 4,196,147 ones.
The observations require onset plus period at least **8,388,584**
from any eventually periodic continuation. A binary automaton reading
the index needs at least **524,231** states most significant digit
first, or **524,220** least significant digit first. The bounds on
states use deterministic automata with output on the final state,
reading standard binary expansions of positive integers.

These are prefix results. The three [Rule 30 problems](https://www.rule30prize.org/)
remain **OPEN** here. In particular, finite automaton bounds say
nothing comparable to a general machine time lower bound.
The [earlier continued-fraction and kernel study](../05-knowledge/results/rule30_continued_fraction_2adic_20261113/README.md)
supplies the \(2^{22}\)-bit comparison. Its weight 2,097,861 is
reproduced by the moving coordinate calculation here.

## Exact period cost

For a length-\(N\) prefix, let \(L_p\) be the longest terminal match
with its delay by \(1\le p\le N\), allowing overlap. The earliest
compatible onset is \(N-p-L_p\). Indeed all entries from that index
through \(N-1-p\) agree with their translates, and if a preceding
entry exists it disagrees. Thus
\[
       \min(\text{onset}+\text{period})=N-\max_p L_p .
\]
Taking the last \(p\) entries as a repeating pattern attains the
bound for some continuation. The C++ calculation uses the Z algorithm
on the reversal. The Python check searches for the longest suffix
appearing inside the prefix with its final byte removed.

| \(N\) | ones | best match | delay | onset | cost |
|---:|---:|---:|---:|---:|---:|
| 32,768 | 16,525 | 17 | 29,996 | 2,755 | 32,751 |
| 262,144 | 131,389 | 19 | 250,475 | 11,650 | 262,125 |
| 2,097,152 | 1,049,188 | 21 | 243,614 | 1,853,517 | 2,097,131 |
| 4,194,304 | 2,097,861 | 22 | 1,425,170 | 2,769,112 | 4,194,282 |
| 8,388,608 | 4,196,147 | 24 | 7,576,141 | 812,443 | 8,388,584 |

## Every node, every nonempty parity

At depth \(d\) put \(w=8^d\). For each \(0\le r<w\), take the eight
children
\[
        b_j(m)=c_{8wm+wj+r},\qquad 0\le j<8,\quad 0\le m<N/(8w).
\]
For each nonempty subset of children count how often their XOR is 0
and how often it is 1. The table gives the minimum of the smaller
count over all nodes and all 255 masks. Bit \(j\) of the displayed
decimal mask selects child \(j\).

| \(w\) | samples per node | minimum minority count | attaining \(r\) | mask |
|---:|---:|---:|---:|---:|
| 1 | 1,048,576 | 523,069 | 0 | 19 |
| 8 | 131,072 | 64,952 | 0 | 158 |
| 64 | 16,384 | 7,897 | 30 | 6 |
| 512 | 2,048 | 925 | 366 | 157 |
| 4,096 | 256 | 90 | 2,635 | 200 |
| 32,768 | 32 | 2 | 2,572 | 144 |

The integer Walsh transform of each byte histogram gives the zero
count minus the one count. The checker independently reads an
extremizing mask at every depth. Across 37,449 nodes and 9,549,495
tests the eight words together with the constant one are always
linearly independent over \(\mathbb F_2\). Even deleting any single
sample per node preserves this independence.

**Three coordinate systems.** The same margins hold after converting
each eight-bit vector to the Rule 90 left edge through seven steps.
This binary Pascal matrix is triangular with diagonal one, so it
permutes nonzero linear functionals. They also hold when children
are ordered by the next three shortcut Collatz parities. Indeed for
the [finite parity map](gilbreath-six-collatz.md#the-collatz-analogy-made-exact),
\[
          T^{3d}(r+w j)=T^{3d}(r)+3^{h(r)}j,
\]
where \(h(r)\) counts odd steps in the first \(3d\). The multiplier is
odd, hence the eight residues give all eight three-bit itineraries.
This permutation depends on the parent and does not depend on \(m\).
Here the transformation acts on the **indices**, without identifying
Rule 30 dynamics with Collatz dynamics.

**Hostile control.** Even the purely periodic word \(1_{9\mid t}\)
passes the local independence test at every depth given nine samples
per node. At a node, each child hits a single residue of \(m\bmod9\),
all eight are distinct since 8 is invertible modulo 9, and one residue
is unused. Thus at least one bit of each sign occurs in every nonzero
parity. Infinite repetition of this local test would still be insufficient.

## Distinguishing whole states

Instead of only siblings, compare continuations of all prefixes. For
most significant digit first, take \(1\le q<2^{19}\) as a high part.
Append all 31 binary strings of lengths 0 through 4, including leading
zeros within a suffix. All resulting indices are in the sample.
Their 31-bit answer vectors have 524,231 distinct values. Two prefixes
reaching the same state would have identical vectors.

For least significant digit first, take every low part of width
\(0\le j\le18\), padded to exactly that width. Append the reversed
binary expansions of \(m=1,\ldots,31\), giving \(c_{2^j m+r}\).
All continuations are valid, even when the low part ends in zeros.
Together these vectors have 524,220 distinct values, or 299,569
when restricted to \(j=0,3,\ldots,18\). The latter also bounds the
state count for least significant **octal** digit first using the
same high integers written in octal.

For a linear representation over \(\mathbb F_2\), a cut after the
high or low digits factors the output matrix through the state space.
The exact binary ranks of \((c_{wm+r})_{1\le m<N/w,0\le r<w}\)
at \(w=8,64,512,4096,32768\) are respectively
\(8,64,512,2047,255\). Each is full rank for its dimensions.
Any such representation needs dimension at least 2047. This costs
only a rank bound, without equating linear dimension with state count.

Unbounded ranks across growing cuts would settle nonperiodicity.
A word eventually periodic after \(t_0\) with period \(p\) has at
most \(t_0+p\) distinct rows in every such cut matrix. That missing
growth assertion is substantially stronger than local independence.
Likewise the finite Walsh margins do not prove a limiting frequency.

## Reproduction

The [generator](../04-computation/experiments/eight_rule30.cpp) stores
physical site \(j-t\) as bit \(j\), so the left, center and right inputs
shift by 2, 1 and 0 places. At date \(t\) only
\(\max(0,2t-N+1)\le j\le\min(2t,N-1)\) is needed, intersecting the
seed cone with the backward cone of the last center sample. A bit
discarded below this interval cannot catch up with the lower edge.
Above it the seed has yet to arrive or no sample needs the bit.
The [checker](../04-computation/experiments/eight_rule30.py) uses
NumPy, verifies a separate signed-site simulation for 1024 ticks
and brute-forces all period costs through length 256.

~~~sh
d=$(mktemp -d)
c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
"$d/center" 8388608 "$d/bits"
python3 04-computation/experiments/eight_rule30.py "$d/bits"
python3 -O 04-computation/experiments/eight_rule30.py "$d/bits"
~~~

The one-byte-per-bit output has SHA-256
~~~text
7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435
~~~
