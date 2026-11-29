# A necessary Hamilton-cycle count inside the receiver

**FINITE-EXACT reductions with open survivors.** Start on either upward arc of the displayed ten-site fork. Add two common vertices, keeping the first above the second and allowing every comparison with the original ten. Keep every labeled choice producing an absolute gain of two. At an arbitrary vertex off the flipped arc, substitute the same nonempty tournament \(T\) on both sides. From 458 such pairs and 4,580 possible sites, only **nine choices of pair and site** survive the tests below for an exact \(E_{61}\pm1\) flip. Counting receiver size and which side takes the upper target leaves **51 cases**, with receiver orders ranging from 31 through 53 (with gaps). In 33 of those cases one can read a nonzero residue of the receiver's number of directed Hamiltonian cycles from the proposed path counts alone. None of the 51 cases has a constructed receiver. Converse gives the corresponding conclusions with all arrows reversed; exchanging the two added vertex labels removes the fixed comparison convention. [The two-contact construction](ROOTS.md)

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

## A receiver requires a strong component on at least ten vertices

**FINITE-EXACT.** None of the 51 surviving endpoint cases admits a receiver whose strongly connected components all have at most nine vertices. This excludes every ordering, multiplicity and choice of component classes within that bound.

Every odd cycle lies inside one strong component. The packing polynomial of an ordered join is therefore the product of the component polynomials. Write \(w(S)=(W_S(1),\ldots,W_S(6))\). Inclusion–exclusion expresses both target heights as integral linear forms in the six coordinates of \(w(T)\). Any common divisor of a component's six coordinates divides both heights because \(w(T)\) is their coordinatewise product across components. Since \(\gcd(E_{61}-1,E_{61}+1)=1\), only components with coordinate gcd one are eligible.

At orders one through eight there are respectively \(1,0,0,1,2,11,69,953\) distinct eligible vectors. At order nine, 112,020 of the 178,133 strong classes pass the gcd test, giving 30,265 distinct vectors. Sort these vectors lexicographically and split them into four consecutive groups of nearly equal size. For each smaller order use a single group. At order nine the computation recovers \(W(q)\) from the leading term \(q^9\), the triangle term \(2t_3q^7\), and the three exact color evaluations \(W(1),W(2),W(3)\), which determine the remaining coefficients of \(q,q^3,q^5\).

For every multiset of groups of the required total order, multiply their coordinate minima and maxima separately to enclose \(w(T)\) in an integer box. Include a constant coordinate equal to one. Let \(A,B\) be the two rows giving the predicted heights minus the respective targets. On an exact receiver both rows vanish, as do \(A-B\) and every \(B_iA-A_iB\). To bound a row on a box, choose each coordinate's lower or upper endpoint according to its coefficient's sign. Of **148,285** case/multiset combinations, every box has at least one of these rows strictly on one side of zero. This bound uses both target magnitudes and applies independently of the Hamilton-cycle residue. [Join sieve](join_receivers.py) · [Order-nine profiles](join_nine.cpp) · [Order-one through eight representatives](../../../session212/cycle-levels/MANIFEST.json)

With the chart transcript from above and nauty's `gentourng`, reproduce the bound with

~~~sh
python3 -B receiver_cycles.py < /tmp/chan-unit-profiles > /tmp/chan-unit-cases
c++ -std=c++17 -O3 join_nine.cpp -o /tmp/chan-join-nine
gentourng -cq 9 | /tmp/chan-join-nine > /tmp/chan-nine-profiles
python3 -B join_receivers.py /tmp/chan-unit-profiles /tmp/chan-unit-cases /tmp/chan-nine-profiles
~~~
