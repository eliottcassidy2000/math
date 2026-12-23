# Two triangle insertions with an exact successor and a common parent

**PROVED.** There is a two-vertex replacement taking the ordinary
Hamiltonian path count of a strong tournament from \(L\) to \(L+2\).
Both numbers are units modulo three. The parent after deleting the two
vertices is the **same labeled one-apex tournament**. The construction
allows every lower class \(2,5,8\bmod9\), with an arbitrary binary
word in the middle. The two inserted vertices in either extension
complete two disjoint directed triangles.

An exact formula uses \(r\ge1,\ I=r\bmod2,\ 0\le J\le1-I\) integral.
Write \(P=3r,Q=5r\) also for their unpadded binary strings. Let a bar
mean reverse complement, and use juxtaposition for concatenation.
For an arbitrary binary string \(w\), including the empty string, put
\[
 b=P\,0101\,(1-J)\,w\,(J+I)\,\overline{Q\,1001}.
\]
If \(G(b)\) counts paths on the transitive chain with an apex beating
the one sites, the two actual counts are
\[
       L=9G(b)+135r+14-3I-6J,\qquad L+2.                  \tag{1}
\]
Building on the [marked difference](chan-pak-bounded-flips-for-integer-differences.md),
the two readings here come with an explicit smaller **ordinary**
parent. They still do not give a successor from every prescribed
height. The parent must have a particular form and count.

## Binary collapse with all mixed cycles retained

Start with an ordered list of singleton and directed triangle blocks,
all edges between blocks pointing forward. Give one apex arbitrary
contacts. Let \(k\) count triangles. For block \(i\) put
\(h_i=1\) or 3 for its order and \(s_i\) for its number of apex wins.
Encode \(s_i\) as a word \(b_i\) of one or two bits respectively,
including leading zeros. Write \(d_i\) for the integer represented by
the reversal of \(b_i\), and \(p_i\) for the binary integer of all
earlier words. First and last bits are \(f_i,l_i\).
The concatenation \(b\) is realized by keeping two sites of each
triangle in their directed order. Indeed for split contacts choose
a crossing arc with the desired orientation, and for uniform contacts
either arc direction can be read in its directed order.

The [marked triangle divisibility proof](../05-knowledge/results/shannon_chanpak_marked_triangle_run_divisibility_20261211.md)
gives \(3^{\max(0,k-2)}\mid H\), and the
[triangle contact formula](../05-knowledge/results/shannon_chanpak_apex_triangle_contact_sharp_gaps_20261212.md)
evaluates a chain consisting only of triangles. Here we compute the
full correction to the binary parent for arbitrary singleton gaps.
With \(H\) the enlarged tournament count,
\[
\begin{aligned}
 H/3^k-G(b)
  ={}&\sum_i (d_i-s_i)p_i\\
    &+\sum_{i:h_i=3}\left(\tfrac23[0<s_i<3]-2[s_i=2]\right)\\
    &+\sum_{i}\left(\frac{s_i(h_{i+1}-s_{i+1})}{h_i h_{i+1}}
                       -l_i(1-f_{i+1})\right).              \tag{2}
\end{aligned}
\]
The last sum uses consecutive blocks only.

To prove (2), apply the
[odd-cycle packing identity](chan-pak-disjoint-triangle-cost.md).
After division by \(3^k\), the packings avoiding the apex contribute
one. A cycle using only the apex and one block contributes \(2/3\)
for split triangle contacts, zero otherwise. For a cycle starting
after the apex in \(i\) and ending in \(j>i\), put
\(a=\sum_{i<t<j}|b_t|\). Its normalized contribution is
\[
       s_i(h_j-s_j)\left(2^a+
                \frac{[j=i+1]}{h_i h_j}\right).
\]
Indeed, with a prescribed starting or ending vertex the two endpoint
blocks have path polynomials \(x\) or \(x+x^2+x^3\), divided by
their orders. Unused sites there cannot support another cycle.
An intermediate block contributes \(1+x\) or \(1+x+x^2+x^3\)
after normalization, counting also the unused block with its own
packings. Evaluation at 1 plus evaluation at \(-1\) selects an
even number of sites with weight two. This proves the contribution.

For the collapsed binary word, the ordinary nonadjacent inversion
weight at distance \(d\) is \(2^{d-1}\), with one extra at distance
one, as in the [two recursions](chan-pak-two-recursions-and-exact-counts.md).
Summing the exponential part over the two endpoint blocks now gives
\(s_i(h_j-d_j)2^a\), since a last loss reads from the opposite end.
Summing its difference against the preceding starts gives the first
line of (2). The within-block and adjacent bonuses give the other
two lines. No assumption on the high bits was used.

For \(k\ge2\) this also determines the first possible ternary digit,
\[
 H/3^{k-2}\equiv
 -\sum_{i:h_i=h_{i+1}=3}s_i s_{i+1}\pmod3.                \tag{3}
\]
In particular a prime \(>3\) in this family uses at most two triangles.
If there are two, they **must be adjacent** and both contacts must
split. Conversely those two conditions ensure \(3\nmid H\) when
\(k=2\). Just one intervening singleton kills the terminal
\(-1\) evaluation above. More generally if all triangles are
separated, \(3^{k-1}\mid H\) for \(k\ge1\).

## Why the ratio is three to five

Take two adjacent triangles represented by four bits with an
ordinary nonempty binary prefix of value \(p\) and a nonempty
following word. Let \(i=p\bmod2\) and \(j\) indicate that the
following word begins in zero. Substituting into (2) gives

| four bits | two apex win counts | \(H-9G(b)\) |
|---|---|---|
| 0101 | \(1,1\) | \(45p+14-3i-6j\) |
| 1001 | \(2,1\) | \(27p+16+3i-6j\) |

In the first row both reversed digits gain one. The two prefixes
are \(p\) and \(4p+1\). In the second row the first digit loses
one, and the second gains one on \(4p+2\). Thus the slopes divided
by nine are \(4+1\) and \(4-1\). The primitive positive matching
equation is \(5P=3Q\). The choice of 3 and 5 comes directly from
the two-bit shift and the two possible orders of the split contacts.

Use the first row on \(b\), then the second row on \(\bar b\).
The two prefixes \(P,Q\) have the same parity \(I\). The respective
following indicators are \(J,J+I\). Since \(G(\bar b)=G(b)\)
by reversing paths, the difference is
\[
       27Q-45P+2+6I-6((J+I)-J)=2.
\]
Reverse all arcs and the order in the second tournament to recover
the original labeled parent. Both boards are strong, since the
first site is beaten by the apex, the last beats the apex and
the entire list can be traversed in order. This proves (1).
The three residues follow by reducing (1) modulo nine.

**The other possible match.** In fact we can classify all positive
prefixes and both independent guard bits for these two rows. Write
\(i=P\bmod2,\ i'=Q\bmod2\), with following indicators \(J,J'\).
The difference is two precisely when
\[
            3(3Q-5P)=-i-i'+2(J'-J).
\]
The right side lies in \([-4,2]\), so is zero or \(-3\).
Zero gives exactly (1). The second case requires opposite parities,
\(J=1,J'=0\), with
\[
             P=3r+2,\quad Q=5r+3,\quad r\ge0.
\]
Conversely these parameters always work, with middle segment
\(0\,w\,0\) and lower height
\(9G(b)+135r+98-3(r\bmod2)\). This classifies the guard choices
in this two-row comparison only.

**Edit convention.** Delete the two extra vertices of one board,
keeping every comparison on the parent, then insert the other
two. Alternatively align both full ordered lists by rank, putting
each triangle in path order with its third arc backward.
At most four ordinary arcs differ. The \(P,\overline Q\) portions
of the apex row agree. The remaining portion has length
\(12+|w|\), so at most \(16+|w|\) arc flips suffice. For a constant
or two-periodic middle word the copies of \(w\) are shifted by two
ranks and agree throughout their overlap, giving at most 18 flips
at arbitrary length. These estimates concern one successor. They
do not say its output is the next eligible input.

## The exact integer test and the price of fixed width

For a prescribed odd \(N\equiv2\bmod3\), choose \((I,J)=(1,0),(0,0)\)
or \((0,1)\) according as \(N\bmod9=2,5,8\). At any \(r\) of parity
\(I\), put \(c=135r+14-3I-6J\). Then
\[
                        G(b)=(N-c)/9                        \tag{4}
\]
is an **if and only if** test for the lower height, with an odd
integer on the right. Once \(r,w\) are specified, the recurrence
\((p,G)\mapsto(2p+d,G+(1-d)(p+[p\text{ odd}]))\) evaluates the
left side exactly, beginning at \((0,1)\). For a prime \(p>3\)
test \(N=p\) if \(p=2\bmod3\), and \(N=p-2\) otherwise.
Equation (4) is numerically smaller but imposes both end words.
An unrestricted existence theorem at height \((N-c)/9\) would
not by itself give (4).

Here is what can be obtained simultaneously. Let \(M\ge2\) and
take \(n=n_*(M)\) in the
[logarithmic Zeckendorf theorem](chan-pak-short-run-addresses-and-quotients.md).
For sufficiently large \(N/2^n\), on **both** sides of \(N\) one
can obtain pairs (1) with a no-11 middle of length \(n\) and
\[
 L=N+9M j,\qquad
      0<|j|\ll\sqrt{N\,2^n}/M .
\]
Both members lie strictly on the chosen side. Indeed, at fixed
\(r\) the prescribed-margin argument of that theorem applies to
the middle between the two guard bits, also for unequal prefix
and suffix lengths. Its proof uses only the initial state and
terminal translation, the two endpoint bits, and the blank buffers
inside the middle word. Thus prescribe \(G(b)=(N-c)/9\bmod M\).
For the real scale, write \(\nu(b)\) for the binary value. The
same weighted inversion expansion as in that theorem gives
\[
 G(b)=\nu(b)\nu(\bar b)2^{-|b|}+O(|b|)
      =(15r^2+O(r))2^{10+n}+O(|b|).
\]
The prefixes of the two readings are \(3r,5r\), with ten further
fixed places between the prefixes besides \(w\). Thus the leading
term of \(L\) is \(135r^2 2^{10+n}\). On each side of
\(\sqrt{N/(135\cdot 2^{10+n})}\) choose an integer of the required
parity \(r\) a sufficiently large constant distance away.
The displacement dominates the uniform errors and gives the
stated bound. This is a direct estimate on the quotient in (4).

The width cannot remain bounded for prime coverage. In either
matching branch, for each fixed \(r\) the endpoint inversion and
the lengths of the two prefixes imply
\(2^{|w|}\ll X/(1+r)^2\) when \(L\le X\). Summing first over
word lengths and then over \(r\ge R\) shows that these large prefixes
supply only \(O(X/R)\) heights even for arbitrary words. Thus for
any \(R/\log X\to\infty\) all but \(o(X/\log X)\) primes up to
\(X\) would need a smaller prefix if reached by these branches.
The part of the construction giving uniform real approximation
by varying a large \(r\) cannot alone ensure prime coverage.

For fixed
\(|w|=n\) the endpoint inversion alone gives \(G(b)\ge2^{|b|-2}\)
and the number of choices with \(L\le X\) is
\(O(\sqrt X\,2^{n/2})\), even allowing all words. With no 11
it is \(O(\sqrt X(\varphi/\sqrt2)^n)\) for
\(\varphi=(1+\sqrt5)/2\). Summing this latter geometric bound up
to \(n\le\log_2 X+O(1)\) yields \(O(X^{\log_2\varphi})\).
Hence the required wider set of addresses or additional mixed
corrections cannot be dropped. This gives a quantitative limit
on the exact reduction, leaving Chan–Pak **OPEN**.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_binary_collapse_of_triangle_blocks.py)
compares (2) with direct subset path recursion on 786 lists of
one to four blocks with at most nine ordinary vertices, including
unrestricted singleton gaps in that universe. It exhausts both
matching equations for positive prefixes through 80. A separate
recursion splits each Hamiltonian path before and after the apex
and enumerates all within-block permutations and cuts, respecting
the joining arcs. It agrees with full subset recursion on the 786
lists and independently checks both directed graphs for 450 pairs
from (1). Here are the cases with \(r=1,2\) and empty \(w\).

| \(r\) | \(J\) | parent word | actual counts |
|---:|---:|---|---|
| 1 | 0 | 110101110110010 | 172865, 172867 |
| 2 | 0 | 11001011001101010 | 620627, 620629 |
| 2 | 1 | 11001010101101010 | 618191, 618193 |

There are also literal examples with both entries prime in each
of the three lower classes modulo nine. The same independent split
recursion counts the parent and both extensions. Trial division
through each integer square root certifies the six primalities.

| \(r\) | \(J\) | middle word | \(G(b)\) | actual prime counts |
|---:|---:|---|---:|---|
| 1 | 0 | 0000 | 306487 | 2758529, 2758531 |
| 2 | 0 | 0001 | 1102943 | 9926771, 9926773 |
| 2 | 1 | 0100 | 1096779 | 9871289, 9871291 |

    python3 -B 04-computation/experiments/chan_pak_binary_collapse_of_triangle_blocks.py
    python3 -OB 04-computation/experiments/chan_pak_binary_collapse_of_triangle_blocks.py
