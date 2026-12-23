# Consecutive odd runs by keeping only the binary slope

**PROVED with finite certificates.** For every integer \(m\ge1\),
all the counts
\[
                    S\,2^m+k
\]
occur as ordinary Hamiltonian path counts of strong tournaments on
\(m+11\) vertices, for every odd \(k\) in the indicated closed interval.
Within each row one sequence of labeled tournaments realizes the
entire run. Each increment of two changes at most ten arcs, all inside
the same ten vertices.

| \(S\) | First \(k\) | Last \(k\) | Number of counts | Largest edit in replay |
|---:|---:|---:|---:|---:|
| 6905 | 5313 | 5839 | 264 | 10 |
| 6035 | 4601 | 5059 | 230 | 9 |
| 6000 | 4901 | 5055 | 78 | 9 |
| 6375 | 5057 | 5407 | 176 | 9 |

The first run contains a full period of the odd residues modulo
512 with eight counts left over. The second slope is \(17\cdot355\).

## How the integer error disappears on these targets

Keep the notation of the [parity menu](chan-pak-parity-menu.md).
The ordinary core \(C\) has nine vertices. Let \(b\) beat a set
\(W\) of them. Put \(h=H(C)\), \(k=H(C+b)\), and let \(t\) count
ordered covers of \(C\) by two paths, the first ending outside \(W\),
the second possibly empty. The marked prefix address \(n=2^m\)
has last bit zero and \(P(n)=0\), so only \(S=h+t\) and \(k\)
survive in the [marked formula](chan-pak-remarking-23-and-seven.md).
Different \(h\)'s can now be used at the very same height increment.

Directly, adjoin a chain of length \(m+1\) beating \(C\), with \(b\)
beating just its first site. In a path split at \(b\), if no chain
site follows \(b\), the whole chain precedes the core vertices on
that side. There are \(k\) possibilities, since the chain ends at
a vertex beating \(b\). Otherwise its first site must immediately
follow \(b\), and the other \(m\) chain sites can be assigned freely
to the two sides. The first core segment is either empty (giving
\(h\) choices) or ends at a vertex beating \(b\) (giving \(t\)).
Thus the answer is exactly \(k+2^m(h+t)\). Require a full path in
\(C\) ending outside \(W\). This gives a spanning cycle through
\(b\), the chain and \(C\).

The restriction \(m\ge1\) matters. Number the ordinary vertices
from zero, and let a set bit in the reversal mask reverse the
corresponding pair in lexicographic order, low bit first. Two examples
of (reversal mask, mask of \(W\)) are
\((34363456,446)\) and \((34498435140,444)\). These give the first
two entries of the first row at every allowed scale. At \(m=0\)
their counts are 11081 and 11277. The first chain site now also
ends the chain, so the previous empty-core endpoint argument fails.

## Exact transfer of the fraction \((16n-13)/17\)

Choose any \(m\ge1\) and \(i=0,1,2,3,4\). Set
\[
 \begin{aligned}
 L &=6000\cdot2^m+4915+32i,\\
 n &=6375\cdot2^m+5223+34i .
 \end{aligned}
\]
Then \(17L=16n-13\) and \(L,L+2,n,n+2\) are all strong tournament
counts at order \(m+11\). Indeed the two slopes are \(16\cdot375\)
and \(17\cdot375\), and the last two runs contain the indicated
offsets and both successors. This preserves the affine relation
between two integer values. No condition on point configurations
or their degrees follows from these witnesses.

## Finite verification

The [checker](../04-computation/experiments/chan_pak_fixed_slope_runs.cpp)
uses ordinary tournament representatives supplied in nauty's ASCII
upper-triangle format. The positive certificates need no assertion
that this input exhausts all tournaments. For each ordinary core the
checker counts paths on subsets by first and last vertex. It sums
their products on complementary subsets to obtain the number of
two-slot covers with given incident vertices. This gives \(h,t,k\)
for each of the 512 possible masks by the endpoint formulas in the
parity menu. It retains cores meeting the slope, height and spanning
cycle requirements. An explicit search over relabelings of the nine
ordinary sites then aligns successive cores. The checker counts the
arcs changed after alignment, and independently checks connectivity
and recomputes the **full** counts by adjacency recursion at \(m=1,2\)
on every selected board. The two readings alone also determine both
coefficients of the affine formula.

    c++ -std=c++17 -O3 04-computation/experiments/chan_pak_fixed_slope_runs.cpp -o /tmp/cp-runs
    gentourng -q 9 | /tmp/cp-runs --dump

The optional flag prints slope, offset and the two aligned masks.
The replay uses a C++17 compiler and nauty's gentourng. It took
about seven seconds on the development machine.

**OPEN.** These runs have fixed lengths. Their spacing grows with
the scale. Neither unbounded run length nor coverage between the
runs follows from these four rows.
