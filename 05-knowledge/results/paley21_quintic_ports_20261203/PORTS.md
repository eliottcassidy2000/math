# Exactly which rooted boards work, and a four-flip repair at Fibonacci-zero primes

**PROVED.** The five fixed right boards in the [six-flip construction](../prime_transport_fifth_repair_20261203/REPAIR.md) attain exactly the upper targets \(7p\) with the stipulated simultaneous ordinary heights when \(p=153\) or \(p=160\cdot 2^k+153\) for \(k\ge1\), even when the left tournament has arbitrary order. The coordinatewise extension of the second donor family would require a rooted board of profile \((49,49,15)\). That profile is impossible at every order.

**PROVED and FINITE-EXACT.** Changing the left contacts between the lower stages gives the separate infinite family
\[
 p_k=92120\cdot2^k-9519,\qquad
 p_k-2\longrightarrow p_k,\qquad 7p_k-14\longrightarrow7p_k-12\longrightarrow7p_k
 \qquad(k\ge0).
\]
The last core edit uses three arc flips and gives a designated left vertex one extra directed pentagon. At \(k=7,11\), the final repair uses a fourth flip for the Pollock rows, realizes all five heights with five fixed positive rows on each host, and \(p_k\) is an actual prime satisfying \(p_k\mid F_{(p_k-1)/5}\). At \(k=7\) the lower start is prime too. Every final upper board in these two examples is rigid.

## How many ordered path covers fail to join

Write \(a\) for the root, \(W=A-a\), \(S=N^+(a)\), \(d=|S|\), \(h=H(A)\), \(e=e(A,a)\). The rooted response \(R\) counts ordered covering pairs \((P,Q)\) with \(Q\) a path starting at \(a\), allowing \(P\) to be empty. Cutting a spanning path immediately before \(a\) shows that \(R-h\) is exactly the number of pairs with a nonempty \(P\) whose last vertex is in \(S\). A singleton \(Q=(a)\) contributes \(\sum_{x\in S} e(W,x)\). Every other failed pair has distinct \(x,y\in S\) as the last of \(P\) and the first vertex after \(a\).

For each unordered pair \(x,y\) there exist at least two such covers. Set aside the vertices of \(W-\{x,y\}\) dominated by both. The rest has a spanning path whose last vertex beats at least one of \(x,y\); append that one. Use the other as the start of the second path followed by a spanning path of the set-aside vertices. If the remaining set is empty, either choice of first terminal works. Prepend \(a\) to the second path. This proves existence. For parity, suppose \(x\to y\) in \(W\). The covers counted for this pair are in bijection with the union of the spanning paths through \(x\to y\) in \(W\) and the spanning paths through \(y\to x\) after flipping that arc. A path avoiding it contributes to both whole-tournament counts, which are odd by Rédei's theorem. The sum of the two arc usages is therefore even. The classes indexed by different unordered pairs are disjoint.

It follows that
\[
 R-h\ \ge\ d(d-1)+\sum_{x\in S} e(W,x).
\]
For \(d\le1\) the sum is exact. Hence \(R=h\) if and only if \(d=0\), or \(d=1\) with sole outneighbor \(w\) admitting no spanning path ending there in \(W\). The coefficient in the quadratic term is sharp already when \(W\) consists of just the two outneighbors of \(a\). This supplies an intrinsic constraint on the coefficient vectors in the [one-return-arc join, THM-4866](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md).

In the equality case \(e=h(W)\), since all spanning paths of \(W\) end at vertices beating \(a\). Thus \(e=1\) forces \(W\) transitive, by the strong-component factorization and the existence of a spanning cycle in every nonsingleton strong tournament. In its chain order an allowable sole outneighbor \(w\) must precede at least one vertex. All vertices earlier than \(w\) are a transitive source prefix. If there are \(k\ge1\) vertices after \(w\), the number of paths is \(2^k+1\), since each one besides the terminal-root path uses \(a\to w\) and assigns an arbitrary subset of those later vertices before \(a\). When \(d=0\), the whole board is transitive and \(h=1\). Conversely all these forms have \(h=R,e=1\). By the explicit profile differences of the six-flip ports, the desired ordinary changes there are equivalent to these two conditions and the lower finish is \(160h-7\). This proves the claimed exact range. [Previous unique-terminal grammar](../overnight_chanpak_moore_20261126/UNIQUE-TERMINAL-GRAMMAR.md)

## The unachievable lower donor

Suppose a rooted board had \((h,R,e)=(49,49,15)\). The preceding result gives a sole outneighbor \(w\) with \(H(W)=15\) outside the last strong component. Indeed a vertex in the last strong component can terminate a spanning path by cutting a spanning cycle there and prepending spanning paths of earlier components. Write \(W=P\Rightarrow C\Rightarrow V\) as a plain ordinal sum, where \(C\) is the strong component of \(w\), \(V\ne\varnothing\), and \(P\) may be empty. The configurations contributing to \(R(A,a)\) have second path either \((a)\) alone or \((a,w,\ldots)\). Thus \(R(A,a)=H(W)+R(W,w)\). In a cover counted by \(R(W,w)\) the first path contains all of \(P\), and either path may take any subset of \(V\). It follows that
\[
 H(P)H(C)H(V)=15,\qquad H(P)R(C,w) J(V)=34,
 \quad J(V)=\sum_{Y\subseteq V}H(Y)H(V-Y).
\]
In particular \(H(P)=1\). If \(|V|\ge2\), grouping complementary sets pairs the odd summands into an even number of pairs, so \(4\mid J(V)\), impossible. Thus \(V\) is a singleton, \(H(C)=15\) and \(R(C,w)=17\). Busch's bound limits a strong tournament of height 15 to at most six vertices; the order-seven minimum is 25 and the subsequent bounds increase. Exhaustively orienting the nonconsecutive arcs around a fixed Hamilton path through orders 1–6 and testing all roots of the strong height-15 boards gives exactly the responses \(15,18,19,21,23,29,40,45,57,59,63\). This excludes 17 and proves the impossibility at every order. Fixing a path retains at least one labeling of every tournament. [Busch, Theorem 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/) · [Finite certificate](ports_check.py)

## A formula for changing the left contacts

Take a chain of \(n\) vertices and adjoin \(a\), with the last chain vertex beating \(a\). Encode \(a\)'s outneighbors by a set \(T\subseteq\{1,\dots,n-1\}\). An entry \(t\) denotes the vertex with exactly \(t\) later chain vertices. Write \(m=\sum_{t\in T}2^{t-1}\). Then
\[
 e=1,\quad R=1+2m,\quad h=1+2m-2D(T),\qquad
 D(T)=\sum_{s<t\in T}
 \begin{cases}1&t-s=1,\\2^{t-s-2}&t-s\ge2.\end{cases}
\]
For \(R\), choose the second path to have just \(a\), or to enter one outneighbor and then any subset of its later vertices. Both chain subpaths have unique order. For the defect, let \(x,y\) be two outneighbors in chain order at gap \(g\). A first path ending at \(y\) and a second entering at \(x\) allow \(2^{g-1}\) free choices of intermediate vertices. The opposite arrangement allows one choice precisely when \(g=1\). All outside vertices have forced sides. This proves the formula. Multiplying \(m\) by \(2^k\) shifts all addresses by \(k\), preserving every difference in \(D\).

Use chains of length \(10+k\). The lower start takes \(m=49\cdot2^k\), with \(D=13\). The other four stages take \(m=470\cdot2^k\), with \(D=98\). The five fixed right boards in [ports_check.py](ports_check.py) have profiles, in dual coordinates,
\[
 (401,539,35),\ (49,49,13);\qquad
 (343,343,105),\ (343,343,103),\ (343,343,91).
\]
The join puts every cross arc left to right except the one from the right root back to \(a\). Its ordinary height is \(hH_B+R R_B-e e_B\). Substitution gives the five heights at the start of this note for every \(k\). The two lower slopes agree because \((401+539)49=(49+49)470\), and their constants differ by two. Every lower finish here is 36 modulo 49. This construction does not extend to a specified prime outside its sequence.

In the final upper edit, swapping right labels 3 and 4 in the terminal coordinate chart leaves exactly three physical arc differences, all inside the nine-site right board. In the two upper ports the counts of paths starting at the right root on one, two, three vertices in the displayed dual coordinates change from \((1,1,3)\) to \((1,1,4)\). Any directed pentagon meeting both sides must pass through the unique cross return and visit a single left segment starting at \(a\). For any fixed outneighbor \(w\) of \(a\), the length-two left segment containing \(w\) is exactly \(a,w\). Its three-site right contribution rises by one. All longer left segments use at most two right sites, with equal coefficients at the endpoints. Thus every outneighbor of \(a\) gains one rooted directed pentagon, at every \(k\).

## Five synchronized physical marks

The following are the five fixed marked vertices' row indices in each host, with \(F(j)=(j^3-j)/6\) and \(j=1+d^+\). At each recorded endpoint \(H=2\sum F(j)+1\). Append a transitive suffix with the requisite marked labels placed in order at the exterior ranks. The lower hosts use five exterior marks; the upper hosts use four exterior marks and the chain vertex \(w\) at address \(k+2\). The suffix length in an upper host with marked rank \(J\) on \(w\) is \(J-(k+12)\). The last upper suffix edit swaps the rank-3 mark with the unmarked rank-4 vertex. It adds six to the tetrahedral sum while the three core reversals add twelve Hamiltonian paths.

| \(k\) | Lower start and finish | Upper start, intermediate, finish |
|---|---|---|
| 7 | (2,9,14,38,328) → (7,8,19,37,328) | (30,72,97,216,618) → (3,43,103,217,618) → (4,43,103,217,618) |
| 11 | (14,21,28,68,827) → (6,18,24,69,827) | (42,47,85,316,1578) → (3,40,50,318,1578) → (4,40,50,318,1578) |

At \(k=7\), the lower heights are \(11781839,11781841\), both prime. The upper heights are \(82472873,82472875,82472887\). The chosen vertex on the 626-site upper host has 532 then 533 directed pentagons. At \(k=11\) the lower finish is the prime \(188652241\), the upper heights are \(1320565673,1320565675,1320565687\), and the marked pentagons on the 1586-site host rise from 1078 to 1079. Trial division and Fibonacci doubling check both split-prime assertions. This gives an actual overlap of the integer height and Fibonacci color in two examples. The prime behavior of the whole sequence and the row representations for general \(k\) are open.

Both upper repairs have a fixed labelling in which the four physical flips are square-sum edges and exactly one directed square-sum pentagon is born through the designated mark. [Connection to the three initial chains and the four flip states](../square345_pollock_20261203/README.md)

On the upper core, every right site has score at most eight, and the explicit right degrees have multiplicity at most four among themselves at the finish. Each chain vertex has score \(9+t+\mathbf1_{t\notin T}\), with each value occurring at most twice. The root supplies at most one additional site of any score. Thus there is no class of seven equal degrees. No element of order seven can act on the core, since it would have to contain a seven-cycle among sites with equal degrees. Exterior transitive ranks all have different degrees and lie strictly below all core ranks. An automorphism acts freely on directed Hamilton paths, so its group order divides \(7p\) at prime endpoints. When \(p\) is larger than the core order there also cannot be an element of order \(p\). By Cauchy's theorem the whole automorphism group is trivial. This produces the sevenfold height through rooted path counts on rigid hosts.

Run `python3 -B ports_check.py` here. It exhausts 5,405 rooted labelled boards through order five for the cover bound and its equality case, checks all chain contact words through chain length seven, enumerates the strong 15-path cores of the bounded orders, independently computes the five donor profiles and their rooted prefixes by subset dynamic programming and enumeration, and verifies the two actual prime repairs on the labeled hosts. Four flips is a witness; no lower bound on the number of flips is claimed for these new hosts.
