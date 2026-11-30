# An arbitrary tournament between the marked core and its terminal

**PROVED.** Give a nonempty module \(M\) the profile \(x=H(M)\), \(y=Q(M)\), where \(Q\) counts the ways of partitioning its vertices into two ordered directed paths. Either slot can be empty. Form \(C\to M\to z\) with all arcs \(C\to z\), then reverse precisely the arcs from a marked set \(S\subseteq V(C)\) to \(z\).

For \(r\in S\) let \(R_r\) count the spanning words of \(C\) whose only possibly incorrect comparison is the step into \(r\). Put \(b=\sum_{r\in S}R_r\). In these words summed over \(r\), let \(D\) count those for which the letter immediately before \(r\) belongs to \(S\). Then the ordinary Hamilton count of the constructed tournament is
\[
                          (H(C)-D)x+b y .
\]
Indeed, paths using no backwards arc traverse \(C,M,z\) in order, giving \(H(C)x\). A path using \(z\to r\) has the unique block order \(C_1,M_1,z,C_2,M_2\), where \(C_2\) starts at \(r\). Concatenating its core blocks gives one of the \(R_r\) words. The two module blocks form an arbitrary ordered cover, except when \(M_1\) is empty and the last letter of \(C_1\) belongs to \(S\). Those exceptions cost precisely \(Dx\). For a single mark \(D=0\). This direct enumeration counts every path, including the cases of empty initial core or module block.

A transitive chain of \(k\ge1\) spacers has \((x,y)=(1,2^k)\). Thus the intercept and slope already recovered from two different chain lengths are *the exact coefficients for every module*. Ordinal joins multiply both profile coordinates, since each slot traverses its selected blocks in order. Prepending a singleton to \(M\) therefore preserves \(x\) and doubles \(y\). This supplies a literal filling of the missing arcs for the path-cover observer. For comparison, the [Zeckendorf ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md) indexes nonoverlapping cycle packings by positions; here the two-slot profile records the overlap information that the single height omits. The [earlier module sieve](../gauss_zeckendorf_sevenfold_20261129/SIEVE.md) proves the synchronized-prime test for a single affine form.

On the [specified marked cores](CHILDREN.md), the first fork realizes three pairs \(N,7N\) for every nonempty \(M\), with
\[
                 N_0=25x+136y,\quad N_L=25x+272y,\quad N_R=27x+272y .
\]
Use respectively cores \(A,A,B\) with 2,3,3 extra singletons; their companions use \(E,E,F\) with 0,1,2. The same module and all its internal arcs survive each change. More generally take \(k\ge4\), depth \(0\le i\le3\), and \(0\le d<2^i\). The sixteen certified core responses realize
\[
 H_{i,d}=(25+2d)x+34\,2^{k+i}y
                 \quad\text{and}\quad 7H_{i,d}
\]
by adding the nonnegative numbers of singletons specified by each normalized slope. Each transition needs a bounded number of deletions and additions outside \(M\) since the core and the difference in singleton counts are bounded. Children have values \(2H_{i,d}-25x\) and \(2H_{i,d}-23x\). The requested offsets 25 and 23 hold exactly for \(x=1\). For a nonempty tournament this forces transitivity, since any directed triangle contributes two to the odd-cycle packing formula.

## An exact obstruction at three, and simultaneous avoidance of every other prime

**PROVED.** Every \(n\)-vertex tournament satisfies
\[
                         Q(M)\equiv (-1)^n H(M)\pmod 3.
\]
Color each vertex by its slot and multiply the odd-cycle packing formulas in the two colors. A pack \(\mathcal P\) of disjoint odd cycles has weight \(2^{|\mathcal P|}\); the coloring must be constant on every cycle and is otherwise free. Its number of legal colorings is \(2^{n-\sum_{C\in\mathcal P}(|C|-1)}\). All subtracted terms are even, giving the same factor \((-1)^n\) modulo three for every pack. For one slot only the original packing weights occur. More generally, with \(t\ge2\) ordered, possibly empty paths the same coloring proof gives \(Q_t(M)\equiv t^nH(M)\pmod{t^2-1}\), since every exponent removed from \(n\) is even. [Grinberg–Stanley, Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569)

Consequently \(3\mid N_0\) for \(n\) odd and \(3\mid N_L\) for \(n\) even. When \(3\mid x\), every height in the fork is divisible by three. No module and no choice of ordinal-power exponent can make all three heights simultaneously avoid the sieve consisting of 3.

**The prime 3 is the only unavoidable sieve prime for the three forms together.** Take the ordinal sum \(U\) of the following two seven-vertex tournaments, in outgoing row masks:

| Rows | \(H\) | \(Q\) |
|---|---:|---:|
| \(110,92,120,48,97,66,8\) | 71 | 1,012 |
| \(78,124,24,112,33,69,20\) | 91 | 1,244 |

Then \((u,v)=(6461,1258928)\). For each of \((a,b)=(25,136),(25,272),(27,272)\) we have \(\gcd(au,bv)=1\). The sums \(a+b\) are \(7\cdot23,\,27\cdot11,\,13\cdot23\), respectively. The primes \(7,11,13,23\) all divide \(uv\). Given any finite set \(F\) of primes other than 3, use \(M=U^{\oplus e}\) with any positive exponent divisible by \(54\) and by every \(p-1\) for \(p\in F\). If \(p\mid uv\) exactly one summand of \(a u^e+b v^e\) is nonzero modulo \(p\). Otherwise both bases become 1 after exponentiation, and \(p\nmid a+b\) by construction. Thus all three lower counts avoid all of \(F\). They increase unboundedly, each with an attained sevenfold partner. The three lower counts are even pairwise coprime: a common divisor of parent and left must divide both \(25u^e\) and \(136v^e\); a common odd divisor of left and right must divide \(u^e\) and \(272v^e\); and a common divisor of parent and right must divide \(2N_0-N_R=23u^e\), while \(23\mid v\) and \(23\nmid25u\).

Moreover \(u^e,v^e\equiv1\bmod81\). Thus \(N_0,N_R\) are prime to 3 and \(v_3(N_L)=3\) exactly. The three numbers \(N_0,N_L/27,N_R\) avoid *every* prescribed finite set of primes after this synchronization. Division by 27 is an arithmetic readout. The constructions give ordinary tournaments at \(N_L\) and \(7N_L\). Roughness allows products of arbitrarily large prime factors and supplies no prescribed prime on demand.

Run [module_check.py](module_check.py) with Python 3. It independently counts the two finite seed profiles, verifies the general module formula on all sixteen marked cores with transitive, cyclic, and four-vertex inputs, and checks the six unnormalized hosts and the finite sieve through 997.
