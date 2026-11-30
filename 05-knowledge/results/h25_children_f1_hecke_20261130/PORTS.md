# A three-digit flip construction and the cost of a fourth digit

Write \(H(T)\) for the number of ordered Hamilton paths. Put \(h=25+2d\). Appending bit \(b\) means \(d\mapsto2d+b\), hence \(h\mapsto2h-25+2b\).

## Eight labelled tournaments with independent switches

**PROVED by finite witnesses.** On vertices \(0,\ldots,6\), let the larger label beat the smaller except on \((0,2),(0,3),(0,5),(1,4)\). Its height is 25. For \(d=b_0+2b_1+4b_2\), reverse all arcs in row \(i\) whenever \(b_i=1\).

| Bit | Unordered pairs to reverse | Increment at every setting of the other bits |
|---|---|---:|
| \(b_0\) | 03, 05, 45, 56 | 2 |
| \(b_1\) | 01, 02, 24 | 4 |
| \(b_2\) | 14, 15, 34 | 8 |

The switches have disjoint supports. At these eight corners \(H=25+2d\) exactly. In particular the **same** board of height 27 reaches its children 29 and 31. To go from \(d\) to \(2d+b<8\), toggle precisely the rows on which the two addresses disagree. Every reversal is a legal move. Heights along the intermediate flips can leave the interval between the endpoints. The 25-to-25 zero branch can add a sink if a nonempty move is wanted.

Here is a literal filling of the [anchored matrix](../h23_sevenfold_flip_return_20261130/MATRICES.md). Map its six original vertices and terminal \(w\), in that order, to \(5,6,3,2,4,1,0\) in the chart. Put the increasing chain of bit sites after the entire seven-vertex core as an ordinal sum. The chain contributes one spanning order. Orient every originally absent pair as in this outcome, then reverse the inherited pairs on which it disagrees. Among the original prescribed arcs, exactly 6 need reversing for each \(0\le d<4\), and exactly 4 for each \(4\le d<8\). The count includes reversing the \(\operatorname{popcount}(d)\) prescribed chain-to-terminal arcs. These are upper bounds on repair at a common labelled placement. When appending a bit, insert a new first chain site and toggle the differing core rows. This gives a literal addition followed by at most ten old arc flips per digit for three digits. [Sharper one-old-flip chart](CHILDREN.md)

At an even address none of the Hamilton paths closes. At each odd address exactly seven close, all rotations of one directed Hamilton cycle. There is **no common labelled Hamilton path** across the eight boards. In particular even this successful integer-linear chart does not carry along a common set of 25 literal paths. The sevenfold growth test for the same eight boards has separate marked-deletion certificates. [Sevenfold extensions](SEVEN-CUBE.md)

**FINITE-EXACT fourth-digit obstruction for this particular chart.** Keep the ten old controlled comparisons and their bit actions as listed. Allow *arbitrary* common assignments on the other eleven old comparisons and on all seven comparisons to one new vertex. The eight target heights for a leading fourth bit equal to one are \(41+2d\). Of all \(2^{18}\) assignments, 259,542 hit no address, 2,522 hit one, and 80 hit two. None hits three. Thus even a whole new vertex and arbitrary fixed compensation on the free comparisons cannot extend this specific three-bit switch system. The test allows a different rule involving the old controlled comparisons or address-dependent repairs in future constructions. To reproduce, run the following commands from this directory. The C++ checker enumerates all Hamilton orders in each corner, accumulating each order once for each compatible assignment.

~~~sh
python3 ports.py
c++ -std=c++17 -O2 fourth.cpp -o /tmp/h25-fourth
/tmp/h25-fourth
~~~

## Why filling the terminal comparisons interferes with binary place values

**PROVED.** Fix the orientations on a base tournament \(B\). Vary just two arcs from a new terminal \(w\) to distinct old vertices \(i,j\). Let \(\Delta_{ij}H=H_{11}-H_{10}-H_{01}+H_{00}\). With both bit polarities defined as wins of \(w\), the rooted cut formula gives
\[
\Delta_{ij}H=-2K_{ij},\qquad K_{ij}=W(i,j)+W(j,i)\ge H(B-\{i,j\})\ge1 .
\]
Here \(W(i,j)\) sums \(H(B-V(P))\) over directed simple paths from \(i\) to \(j\) using an even number of vertices. Reversing a bit convention changes only the sign of the mixed difference. Any affine digit chart needs zero mixed difference. Thus any common old-arc repairs and any common orientation of the remaining holes fail for **two independently varying, single terminal comparisons**, at any order. [THM-5272, weighted cut form and bank rigidity](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md)

On a completed anchored matrix preserving the old seed \(S\) and increasing chain, sites \(c_i,c_j\) at separation \(\ell=j-i\ge2\) have \(2^{\ell-2}\) ascending even-cardinality paths between them inside the chain. Their complements contain \(S\), so each contributes at least \(H(S)=23\), by monotonicity under vertex insertion. Hence \(|\Delta_{ij}H|\ge46\cdot2^{\ell-2}\). Adjacent sites also give at least 46 from their direct comparison. This quantifies the unwanted interaction at any digit separation.

The obstruction extends to certain *bundles* of compensating terminal arcs. For a transitive base, \(K_{ij}=2^{j-i-2}\) when \(j-i\ge2\): the complement of any path has one order, and half of the interior subsets have even size. Let a first bit vary a nonempty block of arcs with signed changes \(v_i\in\{-1,0,1\}\) in terminal wins and a second bit vary a nonempty later block with changes \(w_j\). If at least one site separates the two supports, the mixed difference factors as
\[
-\tfrac12\Big(\sum_i v_i 2^{-i}\Big)\Big(\sum_j w_j2^j\Big)\ne0 .
\]
The largest occupied power dominates the sum of all smaller occupied powers in each factor. Consequently three independent digit switches supported on three disjoint ordered intervals of one transitive base cannot give an affine height chart, even with arbitrarily many flips inside each interval of terminal comparisons. The seven-vertex construction above succeeds using arcs with different endpoints.

## Sevenfold arithmetic has exactly 23 possible carries

**PROVED.** In the \(d\)-coordinate, \(7h=25+2(7d+75)\). Reading the digits of \(d\) from low to high, initialize \(c=75\); on input \(b\) emit \((c+7b)\bmod2\) and set \(c\leftarrow\lfloor(c+7b)/2\rfloor\). Flush the carry in binary at the end. After \(j\) bits the emitted low part is \(\big(7(d\bmod 2^j)+75\big)\bmod 2^j\). The carry is the remaining quotient of that sum by \(2^j\). Hence the output is \(7d+75\).

The full reachable set is
\[
 \{0,1,\ldots,15,18,20,22,24,37,41,75\}.
\]
After seven input bits the range is precisely \(0,\ldots,7\), closed under both transitions. Two unequal carries have different all-zero continuations, since those continuations emit their binary expansions. Therefore 23 is minimal for a synchronized least-significant-bit-first deterministic encoder with flushing (or infinite zero extension). This is an arithmetic existence statement for the pair of addresses. To finish the tournament conjecture one must realize the two prescribed heights; the two boards need not share a mark or a local move system. [Chan–Pak atom reduction](../chanpak_two_holes_atoms_20261123/README.md)

In the finite-set interpretation near \(\mathbb F_1\), mark a chosen 25-element subset of an \(h\)-element set. Take two copies and identify precisely those 25 elements. This gives \(2h-25\) elements. Identifying only 23 of them gives \(2h-23\). The choice of marks and the identifications are extra data. The inherited pointed odd-cycle packing model has a natural **one**-element mark, the empty packing. The absence of any common Hamilton path in the explicit chart above exhibits the distinction between the finite-set operation and a path-preserving tournament construction. [Pointed sets, cycle packings and deletion](../chanpak_f1_pointed_rails_20261118/README.md)
