# 105 and 106: prime gaps, square gates, and the consecutive-pair handoff

This joins the [summand/multiplicand geometry](../../../07-reflections/the-geometry-of-the-summand-and-multiplicand-graphs-and-why-the-ap-is-the-lrc-wall-s560o.md), the [golden 105/210 Pell chart](../golden_105_210_pell_packing_20261204/README.md), and the [six-contact probe](../chanpak_mahler_backward_port_20261205/six-contacts-four-vertex.md). The numbers 105 and 106 play distinct roles as inputs, as sum layers, and as moduli. The same rules explain many other consecutive pairs.

## 1. Put both projections on one graph

Use a bipartite incidence graph. The left vertices are sum labels \(S\), the right vertices are product labels \(P\), and the edge for an unordered positive pair \(a,b\) joins \(a+b\) to \(ab\). Include repeated operands and units for now, so the doubles and squares are retained. There is at most one edge for any specified \(S,P\), because \(a,b\) are the roots of \(z^2-Sz+P\). Equivalently the graph is the integer locus \(S^2-4P=(a-b)^2\) with a positive pair of roots.

For any consecutive pair \(n,n+1\), the three unordered pairings with repetition have

| Pair | Sum | Product |
|---|---:|---:|
| \((n,n)\) | \(2n\) | \(n^2\) |
| \((n,n+1)\) | \(2n+1\) | \(n(n+1)\) |
| \((n+1,n+1)\) | \(2n+2\) | \((n+1)^2\) |

The sums are an arithmetic progression; the products have steps \(n,n+1\) and second difference 1. Here \(n(n+1)\) is the geometric mean of the two square anchors and lies exactly \(1/2\) below their arithmetic mean. At the raw pair, the Jacobian of \((a,b)\mapsto(a+b,ab)\) has determinant \(a-b\); the double is singular, and consecutive inputs have the smallest possible nonzero determinant, with an integer inverse **to the linearization**. The nonlinear error for changes \(x,y\) is \(xy\) in the product.

Within an even sum layer \(2n\), the product ladder is \(n^2-k^2\), \(0\le k<n\). Within the neighboring odd sum layer \(2n+1\), it is \(n(n+1)-k(k+1)\), \(0\le k<n\). Thus moving a pair off balance spends a **square** or a **pronic number**, depending on which center is held: the spend does not depend on the height \(n\). The nearest distinct product in the even row is one unit below the square; in the odd row it is two units below the maximum. At \(n=105\), the rows \(210,211,212\) have maxima \(11025,11130,11236\); their nearest lower products are \(11024,11128,11235\).

## 2. Two unit-step classification theorems

**Adjacent sums with a common product.** The complete list of products shared by \(S\) and \(S+1\) is in bijection with nonunit unordered factorizations of \(2S+1\). For \(2S+1=(2g+1)(2v+1)\) use the crossed pair and uncrossed pair of the rank-one integer rectangle
\[
\begin{pmatrix}gv & g(v+1)\\(g+1)v &(g+1)(v+1)\end{pmatrix}.
\]
The entries on either matching have the same product, but the diagonal sum is one larger. Explicitly the common product is \(g(g+1)v(v+1)\).

To prove necessity, sort pairs \((a,b)\), \((c,d)\) of the same product with sums \(S,S+1\). Then \(c<a\): at fixed product the sum strictly decreases with the smaller factor. Write \(a=gu,c=gv\) with \(\gcd(u,v)=1\). Equality of products forces \(b=hv,d=hu\). The difference of sums is \((u-v)(h-g)=1\), so \(u=v+1,h=g+1\). Sorting then has \(g\le v\). Conversely the rectangle gives both pairs. Different unordered factorizations give different common products since a pair is unique at fixed \(S,P\), and the rectangle is reconstructed from the two sorted pairs.

For general positive gap \(D\), exactly the same argument gives \(D=\alpha\beta\), \(u=v+\alpha,h=g+\beta\), and
\[
2S+D=(2g+\beta)(2v+\alpha).
\]
Require \(\gcd(v,\alpha)=1,\ g\alpha\le v\beta\) and positive \(g,v,\alpha,\beta\). With these conditions the formulas reconstruct all the pairs, including the product; they provide a finite exact test also for gaps greater than one.

In particular the edge multiplicity across consecutive sum layers is \(\lfloor(\tau(2S+1)-1)/2\rfloor\), where \(\tau\) is the divisor count. Edges absent from the consecutive-sum projection encode **odd primes**, two consecutive absent edges encode **twin primes**, and the connected component between consecutive odd primes \(p<q\) has \((q-p)/2\) sum vertices. If repeats are forbidden, delete the unique equal-pair witness when \(2S+1\) is an odd square; if units are forbidden, only the \(S=4\) unit witness needs removal. These are conventions, not additional primality claims.

**Adjacent products with a common sum.** The only positive labels \(P,P+1\) with one common sum are \(P=n^2-1,\ P+1=n^2\) for \(n\ge2\). The pairs are \((n-1,n+1)\) and \((n,n)\); the shared sum is \(2n\). Indeed at fixed sum, the discriminants of those products must be squares differing by four. Their only nonnegative square pair is \((0,4)\). Removing repeated operands therefore removes *every* unit product bridge. The two projections are not interchangeable: one unit adjacency is governed by compositeness, the other by diagonal squares.

### What the 105/106 neighborhood actually does

* \(104\to105\) shares exactly \(2700\), from \((50,54)\) and \((45,60)\), since \(209=11\cdot19\).
* \(105\to106\) shares nothing, since \(211\) is prime. \(106\to107\) shares exactly \(2520\), from \((36,70)\) and \((35,72)\), since \(213=3\cdot71\).
* On the doubled chart \(210\to211\) is another break (\(421\) prime), but \(211\to212\) has exactly two bridges from \(423=3^2\cdot47\): products \(9940,11040\). These are **not** the middle product \(11130=105\cdot106\).
* The pairs \(24,25\) and \(220,221\) now really do encode \(49=7^2\) and \(441=21^2\): they have respectively one and four common product labels. The diagonal witnesses are \(12^2\) via \((12,12),(9,16)\), and \(110^2\) via \((110,110),(100,121)\). In general every primitive triple on the consecutive-leg/hypotenuse branch \((a,(a^2-1)/2,(a^2+1)/2)\), \(a=2g+1\), gives the square bridge \([g(g+1)]^2\) on its last two entries. For \((15,112,113)\) the square bridge is \(56^2\) via \((56,56),(49,64)\), among four product labels. These graph witnesses do not impose the tournament Hamiltonian gaps or settle the Moore graph.

## 3. Exactly three sum layers can share a square starting at its double

Starting from \((m,m)\) with product \(m^2\), its factor sums contain \(2m,2m+1,2m+2\) iff both \(4m+1=A^2\) and \(2m+1=B^2\): compute the first two discriminants. This gives \(A^2-2B^2=-1\). All positive roots are generated by \(A+B\sqrt2=(1+\sqrt2)^{2j+1}\), yielding \(m=0,12,420,14280,\ldots\), and the pairs are
\[
(m,m),\quad(m+(1-A)/2,m+(1+A)/2),\quad(m+1-B,m+1+B).
\]
The doubled anchor gives a single canonical bridge from layer \(2m\) to \(2m+1\). For \(m=12\) the three pairs are \((12,12),(9,16),(8,18)\), with sums \(24,25,26\). For \(m=420\) they are
\[
(420,420),\ (400,441),\ (392,450),
\quad S=840,841,842,\quad P=176400.
\]

**No positive square has a fourth consecutive factor sum starting at its double.** If \(2m+3\) were also a factor sum, its discriminant \(12m+9\) would be a square and its root would be divisible by 3. Put \(C^2=(4m+3)/3\). Then
\[
(x,y)=(24m+12,\,36ABC)
\quad\text{lies on}\quad y^2=x^3-36x,
\]
since \(x-6=6A^2,\ x=12B^2,\ x+6=18C^2\). The [documented integral-point list of this curve](https://www.lmfdb.org/EllipticCurve/Q/576/c/3#integral_points) contains no \(x>12\) with \(x\equiv12\bmod24\). For a second source, the [Laishram–Shorey integral point computation](https://www.impan.pl/shop/en/publication/transaction/download/product/83356#page=3) gives only \(x=294\) for \(x\ge135\), which is also in the wrong residue class; the remaining \(m=1,\ldots,5\) do not pass the first two discriminant tests. This is a reduction to a known exact integral-point result, not a new integral-point algorithm. Even without it, the fifth candidate \(2m+4\) would require \(m+1\) square, impossible simultaneously with \(4m+1\) square for \(m>0\) by factoring the difference \(4(m+1)-(4m+1)=3\).

## 4. Why 105 is the first nondegenerate join of these rules

Start with \((n,n+1)\) and ask for a positive pair with the same squared norm and sum smaller by exactly two. At sum \(2n-1\) the squared difference between operands must be \(8n+1\). Therefore this works exactly at triangular values \(n=T_k\) with \(n-k-1>0\), and the unique pair is
\[
(n,n+1)\longmapsto(n-k-1,n+k).
\]
The product drops by **exactly \(4n\)** because \(a^2+b^2=S^2-2P\). Put \(m=4n\) and ask whether the **square of that drop** belongs to all three initial factor-sum layers above. The test \(2m+1=8n+1\) is already satisfied; the remaining test is \(4m+1=16n+1\) square. Thus **exactly the triangular numbers whose doubles are triangular** satisfy both requirements, apart from positivity of the new pair.

The old Pell family begins \(n=0,3,105,3570,\ldots\). At \(n=3\) the proposed new pair is \((0,5)\): valid in the zero-adjoined picture but not in the positive graph. This makes **105,106 the first genuinely positive handoff** with these properties:
\[
(105,106)\longmapsto(90,119),\quad
211\to209,\quad11130\to10710,\quad \Delta P=-420.
\]
The three sum layers of \(420^2\) are exactly the \(840,841,842\) chart above. In particular the old golden ratio / square-packing chain \(T_{14}=105,\ T_{20}=210\) has an additional consequence for positive factor pairs, not just the prior \((20,21,29)\) angle doubling to \((41,840,841)\).

There is an exact 113 rotation at that first handoff:
\[
119+90i=(7-8i)(1+14i),\qquad
-105+106i=(7+8i)(1+14i).
\]
The ratio is \((-15+112i)/113\), the normalized **15,112,113** rotation (with a signed leg). The squared norm throughout is \(22261=113\cdot197\). The other sum \(209\) has difference 29, explaining the old \(20,21,29\) occurrence in this different chart. For an infinite line through the example, replace \(1+14i\) with \(j+(15j-1)i\). The same rotation connects \((127j-8,97j-7)\) to \((8-113j,113j-7)\), whose absolute coordinates are consecutive. The more restrictive sum-drop-two condition selects \(j=1\) on this line; the linear Gaussian family is not the full Pell family.

## 5. Two comparisons when 105 and 106 are moduli instead

For the previous six-contact observable, modulo 105 the six weights reduce to \((53,54,15,30,15,30)\); the 64 choices yield only 28 distinct residues. In particular contact 3 and contact 5 cannot be told apart as singletons. Modulo 106 the residues are \((16,82,58,80,12,91)\) and all 64 are distinct. This is an *actual* shift on that fixed observer, but it does not follow from the primality of \(2\cdot105+1\) in the other graph.

For the Fibonacci matrix \(Q=\begin{pmatrix}0&1\\1&1\end{pmatrix}\), the Pisano periods at \(105,106,105\cdot106\) are \(80,108,2160\). The CRT computation uses periods \(3,8,20,16,108\) at \(2,3,5,7,53\), respectively. At 53 the pair \((F_j,F_{j+1})\) is \((0,52)\) at \(j=54\), \((40,46)\) at \(j=36\), and \((0,1)\) at \(j=108\), excluding every smaller divisor of 108. The square anchor \(106^2=11236\) is also the **least index divisible by 106** for any \(Q\)-stable sublattice of \(\mathbb Z^2\): the golden polynomial is irreducible at 2 and 53, so any such lattice lies inside both \(2\mathbb Z^2\) and \(53\mathbb Z^2\), hence inside \(106\mathbb Z^2\), which attains the bound. In contrast the least index divisible by 105 was \(2205=21^2\cdot5\) in the earlier packing chart.

The rules distinguish three notions of a unit move: keep a product and advance the sum (factorization), keep a sum and advance the product (square singularity), or keep the norm and change both (triangular/Pell plus rotation). They are related by the same pair map without being the same move.
