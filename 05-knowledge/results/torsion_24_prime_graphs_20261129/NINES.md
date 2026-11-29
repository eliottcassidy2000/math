# A marked vertex programs every even gain on the same five-site arc

**PROVED, with finite-exact seeds.** For every integer \(x\ge0\), two tournaments on \(5+\operatorname{bitlength}(x)\) vertices differ by reversing the same arc of their first five vertices, and their Hamiltonian path counts differ by exactly \(2x\). At \(x=0\) these are the two distinct five-vertex classes of count nine. In contrast, treating those same five vertices as a single substitution block gives exactly zero gain in *every* exterior tournament. The extra datum responsible for the change is one marked vertex. Here \(\operatorname{bitlength}(0)=0\).

The two classes also arise as the five-site strong cores on two branches of the Berggren construction, where the total Hamiltonian count and scores agree. The torsion comparison labels the one-blue class by \(C_3\) and the three-blue class by \(C_2^2\). These labels identify the starting classes; the tournament construction below uses only their orientations. [Berggren twins](../chanpak_berggren_divisor_twins_20261123/README.md) · [Three-class torsion assignment](../chanpak_shared29_midpoint_20261129/ARITHMETIC.md)

## The smallest departure from a homogeneous block

Use vertex labels \(0,\dots,4\), with outgoing neighbors represented by binary masks. The two row lists are

\[
A=(14,28,24,16,1),\qquad B=(14,28,8,16,5).
\]

They differ only on \(2\to4\) in \(A\). For either tournament the numbers of ordered covers by \(1,\ldots,5\) nonempty directed paths are \(9,66,186,240,120\). These five coefficients can be counted by permuting the five sites, cutting the permutation at allowed positions, and retaining each list whose uncut steps follow arcs. In a homogeneous substitution, splitting a Hamiltonian path at changes of block gives a word in the quotient. The number of ways to fill the runs of the five-site block depends only on these ordered cover counts. Thus the full exterior sees identical heights for \(A,B\), including after arbitrary further homogeneous substitutions. [THM-3121, path-cover walk-content substitution](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md)

Mark vertex 4. Let \(h\) count full paths, \(e\) full paths ending at the root, \(g\) full paths after deletion of the root, and \(u\) ordered covers by two paths whose second starts at the root. The first path may be empty. Directly counting these four quantities gives

| Tournament | \(h\) | \(e\) | \(u\) | \(g\) |
|---|---:|---:|---:|---:|
| One-blue \(A\) | 9 | 1 | 9 | 1 |
| Three-blue \(B\) | 9 | 1 | 11 | 1 |

Read the bits \(b_i\) of \(x\) from least to most significant. For each bit append a new vertex dominated by every earlier vertex, then reverse its arc to the root if \(b_i=1\). The same operations are made on both tournaments. The rooted recurrence is
\[
 h'=h+b_i(u-e),\qquad e'=b_i g,\qquad u'=2u-b_i g,\qquad g'=g.
\]
After \(i\) letters the difference of the split counts is \(2\cdot2^i\), and the end and deletion differences remain zero. The change in the height difference at this letter is therefore \(2b_i2^i\). Summation gives \(H(B_x)-H(A_x)=2x\). Every address uses precisely the original physical reversal, with the changed arc internal to the five-site core and away from the root. The address with \(x=1\) gives \(17\leftrightarrow19\). The integer gain determines the reduced bit word uniquely in this chart. In particular the exact half-gap one here has midpoint 18. [Rooted append formula and proof](../chanpak_moving_root_and_module_interfaces_20261128/README.md)

As a corollary, among gains of the arithmetic shape \(p^2qr\), with \(p,q,r\) distinct primes, this single family realizes exactly those having 2 among the three primes. If 2 is the repeated prime the address is \(2qr\). If 2 is a single prime the address is \(p^2s\), where \(s\) is the other single prime. All other such gains are odd and cannot be a difference of tournament Hamiltonian counts. This statement programs a difference; prescribing either endpoint imposes a second equation. [Divisor balance DB1](../arithmetic_braids_20260917_divisors.md)

## An exact inverse for two prescribed heights

**PROVED.** Fix two rooted tournaments on a common labeled vertex set, and use identical fixed-root bits. For starting registers \((h,e,u,g)\), the final count is
\[
 H(x)=h-e b+u x-gQ(x),\qquad b=x\bmod2.
\]
The same integer \(Q(x)\) applies to both starts. In fact, writing \(a_j=\sum_i b_i b_{i+j}\), it equals \(a_1+\sum_{j\ge1}2^{j-1}a_j\), by expanding the recurrence above. For two requested heights \(L_1,L_2\), write the two register tuples with subscripts. Then the equation after eliminating \(Q\) is
\[
 (g_2u_1-g_1u_2)x=
 g_2(L_1-h_1+e_1 b)-g_1(L_2-h_2+e_2 b).
\]
If the determinant is nonzero, each parity gives at most one nonnegative integer address. Test its parity and evaluate both actual outputs. This is an exact inverse regardless of length. At determinant zero the right side must vanish. If it does, one independent height equation remains. Appending high zeroes to a word changes neither output. [Rooted autocorrelation formula](../chanpak_shared29_midpoint_20261129/ROOTED.md)

**FINITE-EXACT at \(E=2^{60}(2^{61}-1)\).** Fix the one-blue tournament \(A\) and allow every physical reversal into a labeled copy of the three-blue class. There are two eligible arcs, \(\{0,2\}\) and \(\{2,4\}\). This tests the complete five-site isomorphism universe by fixing the labels of \(A\) and permuting all labels of \(B\). Before choosing the root, adjoin \(d\) arbitrary vertices with the same contact patterns on both sides. Each row below includes all choices of root, both endpoint orders \(E\pm1\), both parities and arbitrarily long subsequent fixed-root words.

| \(d\) | Nonzero-determinant cases | Integer addresses surviving division and parity | Exact hits among these | Inconsistent singular cases | Compatible singular cases |
|---:|---:|---:|---:|---:|---:|
| 0 | 40 | 4 | 0 | 0 | 0 |
| 1 | 1,500 | 131 | 0 | 32 | 4 |
| 2 | 113,344 | 2,790 | 0 | 1,280 | 64 |

At \(d=1\), two compatible cases give the flat midpoint state \((h,e,u,g)=(16,0,36,9)\) after the first bit. Its midpoint is always 7 modulo 9, whereas \(E=1\bmod9\). The remaining two cases are the two first-bit choices of a *single* six-site pair. Append to \(A,B\) one vertex beating precisely vertices \(0,2,3\), and mark the new vertex. The heights are \(25,23\), and the common rooted statistics are
\[
                        (e,u,g)=(2,50,9).
\]
Thus an exact crossing for the entire \(d\le1\) experiment is equivalent to solving the single equation
\[
                  E=24-2(x\bmod2)+50x-9Q(x).
\]
The integer 24 here is the measured midpoint of a physical arc reversal. Since \(\gcd(50,9)=1\), this particular pair attains every even midpoint residue modulo every modulus under these same extensions. At \(d=2\) the 64 compatible cases yield 18 distinct states after the first bit. Four states fail already modulo \(\gcd(u,g)\), and fourteen survive that test. [Gcd criterion](../chanpak_shared29_midpoint_20261129/FLAT-MODULI.md) · [All states and exact inversion](nine_gates.py)

## Perfect midpoints on the surviving six-site pair

For every odd \(p\ge5\) put \(E_p=2^{p-1}(2^p-1)\), allowing composite Mersenne factors. The factorization \(E_p-1=(2^{p-1}-1)(2^p+1)\) gives \(E_p=1\bmod9\). Consequently a successful address satisfies \(x=3\) or \(8\bmod18\). From \(0\le Q(x)\le x\) its size satisfies
\[
          (E_p-24)/50\le x\le (E_p-22)/41.
\]
For \(p\ge5\) this forces precisely \(2p-6\) binary digits: the lower endpoint exceeds \(2^{2p-7}-1\), and the upper endpoint is strictly below \(2^{2p-6}\), by substituting \(E_p=2^{2p-1}-2^{p-1}\). At \(p=61\) a reduced witness therefore has 116 added sites and order **122**.

**FINITE-EXACT.** The unrestricted equation on this six-site pair has no solutions at \(p=5,7,13,17,19,31\). At \(p=61\) there are no solutions with a high half \(\lfloor 2^{58}a/b\rfloor\) for any reduced \(1/2\le a/b<1\), \(b\le16384\), with all low halves allowed. Among those high halves, 11,463,705 intersect the required address range. Exactly 17,983,201 full addresses passed the implemented rounded reciprocal bounds and residue test. The unrestricted \(p=61\) equation remains open.

For reproduction put \(s=2^{p-3}\), write \(x=sv+y\), \(0\le y<s\), and let \(z\) reverse the \(p-3\) bits of \(y\). The inherited reciprocal-word bound gives
\[
\frac{50s-(E_p-24+2)/v}{9}-1< z
\le\frac{50s-(E_p-24)/(v+1)}9+\frac{3(p-3)}{4v}.
\]
Choose the high half \(v\), enumerate this bounded window with outward rounding, reverse the low half and evaluate the integer recurrence on each admissible residue. At \(p=31\), all 37,711,909 size-admissible high halves are examined. For \(p=61\), the Farey denominators are small enough that the sampled high halves are distinct. [Reciprocal inverse proof](../chanpak_shared29_midpoint_20261129/HIGH-HALF.md) · [Exact search](flat_24.cpp)

From this directory run

~~~sh
python3 -B nine_gates.py
c++ -std=c++17 -O3 flat_24.cpp -o /tmp/flat-24
/tmp/flat-24 16384
~~~
