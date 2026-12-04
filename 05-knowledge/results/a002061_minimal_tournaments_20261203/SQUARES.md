# The first square-sum pentagon, a Fermat construction, and the fifteen-group tests

Put \(A(n)=n^2-n+1\) for positive indices and \(T_i=i(i+1)/2\). Write \(G_N\) for the simple graph on \(1,\ldots,N\) joining distinct labels with square sum. The identity \(T_i+T_{i+1}=(i+1)^2\) gives an infinite path through the triangular labels. The pointwise affine change \(x\mapsto2x+1\) sends \(T_i\) to \(A(i+1)\) and sends the edge test to “the transformed labels sum to \(2s^2+2\) for an integer \(s\).” This retains the original square-sum relation together with its shifted target set. [A002061](https://oeis.org/A002061/internal)

## A marked minimum tournament from the first cycle

**PROVED with a finite exact base.** The first cycle in the square-sum growth sequence occurs in \(G_{15}\), on the triangular labels \((1,3,6,10,15)\). In order around it the transformed labels are
\[
                         (3,7,13,21,31).
\]
One can check the first fourteen stages by two lists. Vertices \(1,2,4\) arrive isolated; each of \(3,5,6,7,8,9,10,11,12\) adds one edge. The new neighbors of 13, 14 and 15 are respectively \(\{3,12\},\{2,11\},\{1,10\}\). The first two joins link separate components, and the last closes the triangular chain. The graph at 15 has a unique spanning path up to reversal:
\[
 (8,1,15,10,6,3,13,12,4,5,11,14,2,7,9).
\]
Indeed 8 and 9 have degree one. Their attached paths terminate on the pentagon at 1 and 3, respectively. Cutting the pentagon edge between these attachments gives the only spanning path. Its **unique unused edge** is \(\{1,3\}\), whose transformed labels are **3 and 7**. The earlier square-sum analysis established the small path counts; here this edge is retained as the edit mark. [Square-sum arrival results](../session32_square_monster_20261023/SYNTHESIS.md)

Take the transitive tournament in the displayed path order. Reversing the unused comparison leaves an active interval of five consecutive vertices, \((1,15,10,6,3)\). All other vertices are transitive padding. The active interval has exactly **9** Hamiltonian paths after the reversal and one before it. Every other edge of the pentagon is consecutive in the displayed order and its reversal alone still gives a total order. Five vertices are minimal for 9: on at most four, direct enumeration gives at most five paths. This identifies a specific smallest realization and the physical comparison producing it.

## Exactly which triangular chains give a one-chord construction?

**PROVED.** For \(i\ge1,d\ge2\), order the vertices \(T_i,T_{i+1},\ldots,T_{i+d}\) transitively. If the two ends have square sum, the square-sum graph supplies a marked closing edge. Reverse that edge in the tournament. There is one increasing path avoiding the reversed edge. Every path using it consists of an increasing prefix ending at the largest site and an increasing suffix beginning at the smallest site. Each intermediate vertex independently chooses its side. Thus the resulting count is exactly \(1+2^{d-1}\). Removing an external transitive prefix or suffix has no effect on either count.

A positive triangular start exists **if and only if**
\[
 (d\text{ even and }d\ge4)\quad\text{or}\quad(d\equiv1,7\pmod8\text{ and }d\ge15).
\]
In fact the integer \(s\) and the endpoints satisfy
\[
 (2s-(2i+d+1))(2s+(2i+d+1))=d^2-1 .
\]
For \(d=2k\), both factors are positive odd. Their largest difference comes from the pair \((1,d^2-1)\), giving \(i=k^2-k-1,\ s=k^2\). This supplies a positive start for every even \(d\ge4\) and excludes \(d=2\). For odd \(d\) factor instead
\[
  (s-v)(s+v)=L=(d^2-1)/4,\qquad v=i+(d+1)/2.
\]
Here \(L\) is even, so both factors must be even. This requires \(4\mid L\), equivalently \(d\equiv1,7\pmod8\). In that case the maximum possible \(i\) occurs for the factor pair \((2,L/2)\) and is \((d^2-1)/16-1-(d+1)/2\). It is negative for \(d=7,9\) and positive for every qualifying \(d\ge15\). Other qualifying starts at fixed \(d\) are recovered from the remaining parity-compatible factor pairs.

In particular this operation constructs **every Fermat height** \(2^{2^k}+1\) for \(k\ge4\) with one marked chord on \(2^k+2\) vertices. The smaller four Fermat heights are outside this specific triangular-chain construction. At \(k=4\), the only positive start for span 17 is \(i=8\), by the even factor pairs of 72. This gives the actual edge \(T_8+T_{25}=36+325=19^2\) and the count \(65,537\). The 18 sites give an upper bound on unrestricted tournament order. This construction does not require primality of the Fermat height.

## An actual elliptic kernel at each A002061 label

**PROVED.** On \(E:y^2=x^3+b\), \(b\in\mathbb Q^\times\), let \(\omega^2+\omega+1=0\) and let \(\omega\) act by \((x,y)\mapsto(\omega x,y)\). Over the algebraic closure put \(K_n=\ker([n]+\omega)\). This is cyclic of order \(A(n)\). In the complex uniformization, the lattice is homothetic to \(\mathbb Z[\omega]\): it is a fractional ideal up to scaling since it is stable under \(\omega\), and the Eisenstein ring is Euclidean. The kernel is consequently the additive group of \(\mathbb Z[\omega]/(n+\omega)\), which is \(\mathbb Z/A(n)\mathbb Z\) by setting \(\omega=-n\). On this cyclic group, \(m+\omega\) acts as multiplication by \(m-n\), giving
\[
             |K_n\cap K_m|=\gcd(A(n),m-n).
\]
The degree-21 label of the pentagon has the exact kernel decomposition
\[
 5+\omega=(2+\omega)(2-\omega),\qquad
 K_5=K_2\oplus\overline{K_3}.
\]
Here \(2-\omega=3+\bar\omega\), so the second summand has order seven, the first has order three, and their coprime orders give the full kernel. Thus the two degrees on the unused square-sum edge supply, with the indicated conjugation, the two factors of the 21-point kernel. At the degree-57 Moore label the corresponding formula is \(8+\omega=(2+\omega)(3-2\omega)\). The second norm is 19. This extends the prior numerical norm identity to specified elliptic subgroups. [Earlier Eisenstein step](../eisenstein_odd_leg_chanpak_calibration_20261203/README.md)

Complex conjugation sends \(K_n\) to \(K_{1-n}\) since the two defining endomorphisms are associates after conjugation. Thus a rational point in \(K_n\) belongs to a subgroup of order \(\gcd(A(n),2n-1)=\gcd(A(n),3)\). At \(n\equiv2\pmod3\) the subgroup of order three consists of the point at infinity and \((0,\pm\sqrt b)\): these are the fixed points of \(\omega\), their tangents have triple intersection, and \(3\mid n+1\). Consequently \(K_n(\mathbb Q)\) is cyclic of order three exactly when \(b\) is a square and \(n\equiv2\pmod3\); it is trivial otherwise.

For **arbitrary** elliptic curves over \(\mathbb Q\), there is another exact observer. Uniformly over every such curve,
\[
 E(\mathbb Q)[A(n)]=E(\mathbb Q)[\gcd(A(n),21)] .
\]
Indeed \(A(n)\) is odd, has no prime divisor \(2\bmod3\), and has 3-adic valuation at most one. Apply Mazur's classification of rational torsion. Of its fifteen types, nine remain invisible at every index. The five \(C_3,C_6,C_9,C_{12},C_2\times C_6\) respond with \(C_3\) at \(n\equiv2\pmod3\); the remaining type \(C_7\) responds with \(C_7\) at \(n\equiv3,5\pmod7\). The two predicates define a universal function of least period 21: the first forces a multiple of three, and the two-element proper subset of \(\mathbb Z/7\) has trivial translation stabilizer. Their four response patterns have multiplicities \(10,5,4,2\) for gcd \(1,3,7,21\) respectively in each period. At the Moore label **every rational curve has \(E(\mathbb Q)[57]=E(\mathbb Q)[3]\)**. Recovering the 19 requires finer data. [Mazur, Theorem (8)](https://www.numdam.org/article/PMIHES_1977__47__33_0.pdf) · [Previous fifteen-group and square-sum criterion](../torsion_thresholds_square_sum_20261129/README.md)

## Exactly what Monster and Baby Monster orders detect

**PROVED using cited group orders.** The Ogg primes that divide at least one \(A(n)\) are precisely \(3,7,13,19,31\); each divides the order of the Baby Monster. Indeed for \(p\ne2,3\), roots of \(A(X)\pmod p\) are exactly the elements of multiplicative order six. Hence there are two roots for \(p\equiv1\pmod3\) and none for \(p\equiv2\pmod3\). The ramified prime 3 occurs once in \(A(3k+2)=3(3k(k+1)+1)\). Comparing Ogg's list shows that all four primes in the Monster order absent from the Baby Monster order, namely 29, 41, 59, 71, are invisible along this entire sequence. The five labels on the first pentagon supply all accessible primes except 19, which enters at \(A(8)=57\). These five primes first appear at indices \(2,3,4,8,6\) respectively in the order \(3,7,13,19,31\). [Duncan–Ono on Ogg's coincidence](https://www.sciencedirect.com/science/article/pii/S0022314X15002048) · [ATLAS Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [ATLAS Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/)

There is also an exact **fifteen-valued** comparison which retains prime multiplicities. Write \(M,B\) for the two groups, \(v_p=v_p(A(n))\), and define
\[
 R(n)=\frac{\gcd(A(n),|M|)}{\gcd(A(n),|B|)}
 =7^{\max(0,\min(v_7,6)-2)}\,13^{\max(0,\min(v_{13},3)-1)}.
\]
The ATLAS exponents at 7 are six and two, those at 13 are three and one, and the other accessible primes give identical gcd contributions. Both roots at 7 and 13 are simple. Lifting gives roots at every prime power, and leaving the unique successful next lift gives any prescribed exact valuation. The Chinese remainder theorem then realizes all fifteen values \(7^u13^v\), \(0\le u\le4,\ 0\le v\le2\), infinitely often. Every one of the **first fifteen indices** has \(R(n)=1\). The first deviation occurs at \(n=19\), giving \(A(19)=343\) and \(R(19)=7\); the first 13-contribution occurs at 23. The roots modulo 343 are exactly 19 and 325, the square root and larger summand of the span-17 Fermat chord.

The group-order comparison retains valuations; it does not specify element orders or an action on the square-sum graph. Likewise the rational torsion comparison distinguishes three families of arithmetic groups. Neither comparison supplies a Moore graph or forces a Hamiltonian count to be missing. Run `python3 -B square_roots_check.py` here for the graph, factorization, torsion and group-order checks.
