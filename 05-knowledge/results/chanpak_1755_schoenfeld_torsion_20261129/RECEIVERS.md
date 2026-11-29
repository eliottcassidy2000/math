# A necessary Hamilton-cycle count inside the receiver

**FINITE-EXACT reductions with open survivors.** Start on either upward arc of the displayed ten-site fork. Add two common vertices, keeping the first above the second and allowing every comparison with the original ten. Keep every labeled choice producing an absolute gain of two. At an arbitrary vertex off the flipped arc, substitute the same nonempty tournament \(T\) on both sides. From 458 such pairs and 4,580 possible sites, only **ten choices of pair and site** survive the tests below for an exact \(E_{61}\pm1\) flip. Counting receiver size and which side takes the upper target leaves **51 cases**. In 33 of those cases one can read a nonzero residue of the receiver's number of directed Hamiltonian cycles from the proposed path counts alone. None of the 51 cases has a constructed receiver. Converse gives the corresponding conclusions with all arrows reversed; exchanging the two added vertex labels removes the fixed comparison convention. [The two-contact construction](ROOTS.md)

## Why the highest cycle matters

For a tournament on \(n\) vertices, give each packing of disjoint directed odd cycles weight \(2^b\), where \(b\) counts the cycles of length greater than one. Count each unused vertex as a singleton. Let \(a_j\) sum the weights of packings with exactly \(j\) components. Then \(a_n=1\), all earlier nonzero \(a_j\) are even, and \(j\equiv n\pmod2\). For odd \(n>1\), \(a_1/2\) is exactly the number of directed Hamiltonian cycles, taken up to cyclic rotations.

Set \(L(j,r)=r!{j\brace r}\). The ordered covers satisfy
\[
 F_r(T)=\sum_j a_j L(j,r).
\]
To see this, color the vertices by \(q\) colors. Multiply the Hamilton counts of the color classes, taking the empty count as one, then sum over colorings. The odd-cycle expansion on each color class counts a packing with \(j\) components in exactly \(q^j\) colorings. Inclusion–exclusion requiring each of \(r\) colors to be present gives the identity. [Grinberg and Stanley, tournament power-sum expansion](https://arxiv.org/abs/2307.05569)

Let the two quotient-word vectors at the substituted site be \(u_r,v_r\). Write
\[
 C_j=\Big(\sum_r u_r L(j,r),\sum_r v_r L(j,r)\Big).
\]
These are the two **actual heights with a transitive receiver of order \(j\)**. For any receiver the target vector \(Y\) therefore obeys
\[
 (Y-C_n)/2=\sum_{j<n}(a_j/2)C_j .
\]
This supplies a simple inverse for the Hamilton-cycle coordinate at odd order. Put \(L=\langle C_3,C_5,\ldots,C_{n-2}\rangle_{\mathbb Z}\). The class of \((Y-C_n)/2\) in \(\mathbb Z^2/L\) equals the class of \(C_1\) multiplied by the Hamilton-cycle count. When the remaining columns span rank two, their index \(I\) is the gcd of all their two-by-two determinants. Membership of \(v\) is equivalent to \(I\mid\det(C_j,v)\) for every generator. This determines the cycle count modulo the order of \(C_1\) in the quotient. The principle applies to any pair of marked tournaments with a common module.

For this fork, among the 51 cases the following counts have a forced nonzero residue.

| Required directed Hamiltonian cycles in the receiver | Cases |
|---|---:|
| Odd | 3 |
| 2 modulo 4 | 15 |
| 3 modulo 4 | 6 |
| 5 modulo 12 | 2 |
| 6 modulo 12 | 3 |
| 7 modulo 16 | 2 |
| 15 modulo 16 | 2 |

Thus these 33 receivers would themselves have to be strongly connected. For instance, for contacts 113 and 956 on the first branch, with port 7, see the individual residues printed by the script. Independently, **every** shared receiver of a physical gain two must have uniform-context ideal one: its ideal divides both odd heights and hence their gcd, which divides two. In particular a common receiver with a nontrivial automorphism is impossible. [Uniform-context ideal](../session293_cycle_returns_20261113/control/MODULE_IDEAL.md)

## The finite reduction

There are 4,578 returning sites. Each has distinct two-run coefficients on the two sides. The other two sites permit only one visit, giving gain \(\pm2H(T)\) and the original midpoint whenever its magnitude is two. Thus none of the 458 immediate gain-two constructions can preserve that gain at arbitrarily many **different midpoints** by repeated enlargement of a single common site. For a returning site this follows from eventual sign and growth of the descent coefficients. Also the lower bound \(F_2(T)\ge2^n-2\), one pair of paths for every nonempty proper subset, puts every prospective receiver at \(n\le120\). [General order bound using descents](MODULES.md)

The subset recursion in the C++ program enumerates quotient words. A visit to the marked site may precede the first singleton, follow the last, or intervene between consecutive singletons when both arcs allow it. At most six visits can occur. Descents, the preceding lower bound, and the upper bound \(F_r\le n!\binom{n-1}{r-1}\) leave 2,100 site/size cases. Testing both endpoint orders gives 4,200 vectors. Subtract the compulsory empty packing \(C_n\) and test integrality, membership in the rank-two lattice, and nonnegative slopes. This leaves 75.

Next put \(M_k\) equal to the exact maximum Hamilton count through order ten. For greater sizes bound it recursively by \(\min_{1\le k\le10}\binom nk M_k M_{n-k}\), by cutting the first \(k\) positions in a full path. Choosing the first nonempty color class similarly bounds each ordered cover. These bounds alone exclude 20 more vectors. [Canon through ten, THM-4950](../../../01-canon/theorems/THM-4950-ternary-chan-pak-lane-reduction-and-order-ten-census.md) · [Small-order maxima, THM-585](../../../01-canon/theorems/THM-585-rotational-H-divisibility-and-A038375-maximizer-symmetry.md)

Four more violate linear inequalities over the rationals. Bound \(a_j\) by conditioning on the size \(k\) of the odd component containing the first vertex. For a set of \(k>1\) vertices its weight from spanning cycles is at most \(2\lfloor M_k/k\rfloor\), since cutting a cycle in each of its \(k\) positions gives distinct paths. Singletons have weight one. Also \(\sum a_j\le M_n\), and \(a_{n-2}=2t_3\le n(n^2-1)/12\) by subtracting the transitive triples \(\sum_v\binom{d^+(v)}{2}\) and convexity. Finally impose nonnegativity of the numbers of permutations with each possible number of descents. For \(W(q)=\sum a_jq^j\) these numbers are the coefficients of
\[
 (1-t)^{n+1}\sum_{q\ge1}W(q)t^{q-1}.
\]
Indeed \(W(q)=\sum_r\binom qr F_r\). For a permutation with \(i\) descents, weakly increasing colors along its positions with strict increases at each descent can be chosen in \(\binom{n+q-i-1}{n}\) ways. Reversal interchanges \(i\) and \(n-1-i\). The exact rational feasibility test uses these identities and the two endpoint equations. A feasible rational vector supplies necessary conditions only. [Executable filter](receiver_cycles.py)

From this directory run the following. The final filter uses the Python package `z3-solver`, tested at 4.13.0.0. Everything preceding it uses the standard library and C++17.

~~~sh
c++ -std=c++17 -O3 roots_cube.cpp -o /tmp/roots-cube
c++ -std=c++17 -O3 unit_receivers.cpp -o /tmp/chan-unit-receivers
/tmp/roots-cube 2 0 0 units | /tmp/chan-unit-receivers > /tmp/chan-unit-profiles
python3 -B packing_filter.py < /tmp/chan-unit-profiles
python3 -B receiver_cycles.py < /tmp/chan-unit-profiles
~~~
