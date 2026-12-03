# Odd Dickson levels form an exact lattice of splitting fields

**PROVED.** Set \(F=\mathbb Q(\sqrt5)\), \(\phi=(1+\sqrt5)/2\), \(u=\phi^2\). Let \(D_j(z+z^{-1})=z^j+z^{-j}\), including \(D_0=2,D_1=X\). Write \(L_m\) for the splitting field over the rationals of \(D_m(X)-3\). Then for **every odd** \(m\ge3\) the two equations \(D_m(X)=3,7\) are irreducible and have the same splitting field. Its Galois group is the full affine group on \(\mathbb Z/m\), of order \(m\varphi(m)\). The root correspondence is \(x\mapsto x^2-2\). This extends the [paired quintic and its local test](../golden_colors_quintic_euler_20261203/PRIME_PHASE.md). The earlier [short-side selector](../golden_quintic_recursive_colors_20261203/SELECTION.md) evaluates a different equation involving \(D_7\) in a quintic field. The distinction between order, splitting field and reduction becomes visible at the prime three below.

### Why all odd levels have the full group

Put \(K=F(\zeta_m)\) and take the real \(w=u^{1/m}\). The \(m\) roots are
\[
  x_j=w\zeta_m^j+w^{-1}\zeta_m^{-j},\qquad j\in\mathbb Z/m.
\]
They are distinct since equality of two traces of norm-one pairs means the arguments coincide or are inverses, and \(u\ne u^{-1}\).

For each odd prime \(\ell\mid m\), \(u\) has no \(\ell\)th root in \(K\). First it has none in \(F\): such a root would be a unit, and the units of \(F\) are \(\pm\phi^j\). For the latter fact, scale a positive unit by a power of \(\phi\) into \([1,\phi)\); its integral trace is either \(v+v^{-1}\in[2,\sqrt5)\) or \(v-v^{-1}\in[0,1)\), forcing \(v=1\). The real root \(t=u^{1/\ell}\) has degree \(\ell\) over \(F\). The constant coefficient of its minimal polynomial of degree \(d\) gives \(t^d\) times a sign and an \(\ell\)th root of unity. Reality forces this root of unity to be 1. If \(d<\ell\), Bézout with \(t^\ell=u\) gives \(t\in F\), already excluded. Thus \(t\) has nonreal conjugates. Every real element of the abelian extension \(K/\mathbb Q\) is totally real, since conjugation commutes with all its automorphisms. Any \(\ell\)th root in \(K\) would give the real one by multiplying by a root of unity, a contradiction. Now \(K(w)/K\) is Galois with group a subgroup of \(\mu_m\). If its order were \(h<m\), then \(w^h\in K\) would write \(u\) as an \((m/h)\)th power. This proves that all translations of the \(m\) addresses occur.

Write \(b\in(\mathbb Z/m)^*\) for an automorphism's exponent on \(\zeta_m\) and \(\epsilon=\pm1\) for its sign on \(\sqrt5\). Then \(u\mapsto u^\epsilon\) and \(w\mapsto w^\epsilon\zeta_m^c\) for some \(c\). On \(j\) the slope is \(\epsilon b\). If \(5\nmid m\), the quadratic field \(F\) is disjoint from \(\mathbb Q(\zeta_m)\), since it ramifies at 5 and that cyclotomic field is unramified there. If \(5\mid m\), the sign is \((b/5)\), and \(b\mapsto b(b/5)\) is an involution of the unit group because \((-1/5)=1\). In both cases all slopes occur. Together with the translations this proves the asserted faithful image and transitivity. For the second polynomial replace \(w\) by \(w^2\); doubling the addresses is bijective at odd \(m\). The equivariant bijection of roots gives both irreducibility and equality of splitting fields. [Cyclotomic background, Milne, *Algebraic Number Theory*](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

For any odd positive \(m,n\), with \(L_1=\mathbb Q\), one has
\[
 L_mL_n=L_{\operatorname{lcm}(m,n)},\qquad L_m\cap L_n=L_{\gcd(m,n)}.
\]
Indeed put \(h=\operatorname{lcm}(m,n)\). Applying \(D_{h/m},D_{h/n}\) to a root at level \(h\) projects its address to the two residue classes mod \(m,n\). These determine it uniquely, with compatible projections to the gcd. Thus the kernel fixing both sets of projected roots fixes every root upstairs. This proves the compositum assertion. The degree formula and Galoisness give the intersection degree \(m\varphi(m)n\varphi(n)/(h\varphi(h))=g\varphi(g)\), where \(g=\gcd(m,n)\), and \(L_g\) is already contained in the intersection.

### The distinction between \(2p\) and \(7p\) at polynomial indices

For an odd prime \(p\ne7\), the \(7p\) roots are precisely the Cartesian product of the \(p\)-sheet and seven-sheet sets. The two independent Galois groups act on their respective coordinates, and \([L_{7p}:L_p]=42\). For \(p=7\) the projection from 49 to 7 has seven children per root but its field degree is \(49\); the second independent septic coordinate is unavailable.

At the doubled index the factorization is instead
\[
 D_{2p}(X)-7=(D_p(X)-3)(D_p(X)+3).
\]
These are opposite irreducible \(p\)-sets since \(D_p\) is odd. They already lie in \(L_p\). The \(2p\) roots of \(D_{2p}(X)-3\) are paired by sign. The map \(x\mapsto x^2-2\) sends each pair to a single root of \(D_p(Y)=3\), covering exactly **one** of the two factors above. The map \((D_p(x),D_2(x))\) bijects these \(2p\) roots to \(\{\pm\sqrt5\}\) times the \(p\)-sheet set (Chinese remaindering on the coprime indices 2 and \(p\)). Hence \(L_{2p}=L_pF\).

When \(p\ne5\), \(F\not\subseteq L_p\). On \(K(w)\), the simultaneous operations \(w\mapsto w^{-1},\ \zeta_p\mapsto\zeta_p^{-1},\ \sqrt5\mapsto-\sqrt5\) define an automorphism by disjointness on \(K\) and irreducibility of \(T^p-u\) there. It fixes every traced root. Thus \([L_{2p}:L_p]=2\). For \(p=5\), the quadratic character of the slope recovers the sign on \(F\), so the degree is one. The polynomial \(D_{2p}(X)-3\) is irreducible even at this exception: the stabilizer of address zero at level 5 realizes every multiplier and can exchange the two square-root signs. At \(p\ne5\), transitivity follows from the independent sign and affine actions.

These are actual degree and symmetry differences between doubling and adjoining seven. They do not by themselves realize a tournament with a prescribed Hamiltonian count.

### The septic at a prime, a doubled modulus and a sevenfold modulus

Let \(q\nmid 2\cdot5\cdot7\) be prime, \(\epsilon=(q/5)\), and \(a=q\epsilon\bmod7\). Write \(N_d\) for the number of roots of \(D_7(X)-3\) over \(\mathbf F_{q^d}\). The Frobenius action is affine with slope \(a\). If \(a\ne1\), it has one fixed point and six addresses distributed in cycles of length \(\operatorname{ord}_7(a)\). If \(a=1\), it has seven or zero fixed addresses according as it is the identity or a nonzero translation. In this last case, putting \(k=(q-\epsilon)/7\), the exact split test is
\[
         N_1=7\quad\Longleftrightarrow\quad q\mid F_k.
\]
In the split quadratic case take the multiplicative torus \(\mathbf F_q^*\); in the inert case take the norm-one subgroup of \(\mathbf F_{q^2}^*\). Its order is \(q-\epsilon\). The element \(u\) belongs to it. A root is rational precisely when an argument \(w\zeta^j\) returns under the \(q\)-power map to itself in the split case or to its inverse in the inert case (take seventh powers to distinguish the two). The torus contains all seventh roots of unity, and contains an argument iff \(u^k=1\). The integer \(k\) is even, and Binet's formula gives \(F_k=0\bmod q\) iff \((-u)^k=1\). This proof also applies to any odd level \(m\) coprime to \(q\) when \(q\epsilon=1\bmod m\).

For example when \(q\equiv1\bmod35\), joint quintic and septic splitting is equivalent to \(q\mid F_{(q-1)/35}\), since the gcd of the two individual test exponents is \((q-1)/35\). Its natural density among all rational primes is \(1/840\) by Chebotarev and the degree \(|G_{35}|=840\); conditional on \(q\equiv1\bmod35\) it is \(1/35\). [Chebotarev density theorem, Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

The two extension tests \(N_2-N_1=6\mathbf1_{a=-1}\) and \(N_7-N_1=7\mathbf1_{\text{nonzero translation}}\) detect disjoint phenomena. In fact \(N_{14d}=N_{2d}+N_{7d}-N_d\) for every \(d\ge1\), since each sheet period divides 6 or equals 7, so a period dividing \(14d\) divides \(2d\) or \(7d\). The two excesses have equal mean one over the group: there are seven affine involutions and six nonzero translations among 42 elements.

**A complete single-permutation test at 7, 8 and 9.** The triple \((N_7,N_8,N_9)\) recovers all possible seven-sheet cycle types:

| Transport | Cycle lengths | Returns at 7, 8, 9 |
|---|---|---|
| Identity | 1,1,1,1,1,1,1 | 7,7,7 |
| Nonzero translation | 7 | 7,0,0 |
| Multiplier of order 2 | 1,2,2,2 | 1,7,1 |
| Multiplier of order 3 | 1,3,3 | 1,1,7 |
| Multiplier of order 6 | 1,6 | 1,1,1 |

In particular this detects the cycle type even when the multiplier has not been specified. It loses the exact multiplier within the two inverse order-three or order-six possibilities. For aggregate data an additional trace at length one separates the populations: differences from that trace at 7, 8 and 9 give seven times the number of translations, six times the number of involutions, and six times the number of order-three transports, respectively; the number of identities then follows from \(N_1=M+6I-T\) for \(M\) observations with \(I\) identities and \(T\) translations.

As an experiment take the five supplied PPVW threshold integers as return lengths. Since every possible period is 1, 2, 3, 6 or 7,
\[
  N_5=N_{13}=N_1,\qquad N_{21}=N_7+N_9-N_1.
\]
Their sum with multiplicities \(3,1,2,1,1\) is therefore exactly \(8N_1+14\mathbf1_{\rm translation}+18\mathbf1_{\rm order\,3}\). Its five possible type records give values 56, 14, 8, 26 and 8 in table order. The missing return length eight separates the only collision, between orders two and six. This transfer uses the integer thresholds as test lengths, and makes no identification of elliptic torsion with a Frobenius multiplier.

In contrast, consider solutions modulo the *actual integers* \(q,2q,7q\). For either septic, reduction gives bijections of all three sets. More generally for \(\gcd(n,14)=1\), each solution modulo \(n\) has a unique lift modulo \(2^a7^b n\) for every \(a\ge0\) and \(b=0,1\). At two, 1 is the only root of each reduction and has odd derivative. At seven the polynomials have the single roots 3 and 0 respectively because \(D_7(X)\equiv X^7\bmod7\). A second factor of seven kills both: \(D_7(3)-3=840\) has valuation one at seven, \(D_7(0)-7=-7\), and the derivatives vanish modulo seven. The Chinese remainder theorem gives the result for every \(n\) as stated.

For the two established prime heights, the unique septic roots and their lifts can be written down:

| Ordinary prime height | Root mod \(p\) | Root mod \(2p\) | Root mod \(7p\) |
|---:|---:|---:|---:|
| 233 | 226 | 459 | 1,158 |
| 65,537 | 65,468 | 131,005 | 196,542 |

The numbers of roots before and after the actual four-flip ordinary edits are respectively 1 to 1 at 233, 1 to 0 at 1,631, 1 to 1 at 65,537 and 1 to 1 at 458,759. Both Fermat heights and both Fermat endpoints thus have identical ordinary root counts. This is a direct hostile test for using that count alone to select a prescribed tournament arc. [Physical switches and cut recovery](../five_site_fermat_lifts_20261203/LIFTS.md)

On the seven addresses the Paley winning differences are the three nonzero quadratic residues. Frobenius preserves this tournament exactly when its multiplier is a square, i.e. when \((q/7)(q/5)=+1\). This is the quadratic character of the field \(\mathbb Q(\sqrt{-35})\), since the quadratic subfields of the seventh and fifth cyclotomic fields are \(\mathbb Q(\sqrt{-7})\) and \(\mathbb Q(\sqrt{5})\), respectively. Their signs multiply. Consequently the unique quadratic subfield of \(L_7\) is the field that distinguishes this Paley orientation from its converse. The separate tournament replacement identity records what survives when the seven addresses form an actual module. [Tournament modules and sevenfold path counts](TOURNAMENTS.md)

### The integer defect at every odd level

**PROVED.** Suppose \(m=2h+1\) and \(D_m(x)=c\) for a nonzero integer \(c\) such that \(D_m-c\) is irreducible. Write \(B=\mathbb Z[x]\), \(y=x^2-2\), and split the integral power basis of \(B\) as \(E\oplus O\), generated by the even and odd powers through \(x^{m-1}\). Then the suborder is exactly
\[
                 \mathbb Z[y]=E\oplus cO,\qquad
                 B/\mathbb Z[y]\cong(\mathbb Z/|c|)^h.
\]
Indeed \(D_m(X)=XQ_m(X^2-2)\) for a monic polynomial \(Q_m\) of degree \(h\). Hence \(c x=(y+2)Q_m(y)\). All even powers belong to the suborder and all odd powers belong after multiplication by \(c\). Conversely modulo \(cB\) the element \(y\) satisfies the monic equation \((y+2)Q_m(y)=0\) of degree \(h+1\). This reduces every polynomial in \(y\) to the span of \(1,y,\ldots,y^h\), exactly the image of \(E\). This proves the claimed equality, including odd levels divisible by three.

For the golden pair the index is therefore \(I_m=3^{(m-1)/2}\). It composes as \(I_{mn}=I_m I_n^m\) at every pair of odd indices; the factor is \(I_{7p}/I_p=3^{3p}\). The septic index 27 is the first member with three independent missing ternary coordinates. This is a defect of the two **specified orders** in their common root field. No maximal-order premise is needed.

### The integer defect between the paired septics is exactly 27

Take paired algebraic integers \(y=x^2-2\), \(D_7(x)=3\), and put \(Q(Y)=Y^3-Y^2-2Y+1\). Then
\[
 D_7(x)=xQ(y),\qquad (y+2)Q(y)^2=D_7(y)+2=9,
 \qquad 3x=(y+2)Q(y).
\]
Let \(A=\mathbb Z[y]\subset B=\mathbb Z[x]\). As \(B=A+xA\), the last identity implies \(3B\subset A\). In \(B/3B\) the polynomial for \(x\) factors as
\[
 X(X^3+X^2-1)(X^3-X^2+1).
\]
The cubics have no roots modulo three and are distinct. Squaring and subtracting two identifies the two cubic coordinates under \(x\mapsto-x\); on either cubic, \(y\) generates the residue field since \(Q\) is irreducible modulo three. The rational coordinate maps to \(-2\), distinct from these cubic roots. Thus \(B/3B\simeq\mathbf F_3\times\mathbf F_{27}\times\mathbf F_{27}\), and \(A/3B\) consists precisely of the independent rational coordinate and the diagonal cubic pair (after the indicated identification). In particular
\[
               B/A\simeq(\mathbb Z/3)^3,\qquad [B:A]=27.
\]
This records the full abelian group, not just its cardinality.

Over \(\mathbf F_{3^e}\), the two polynomials have respectively \(1+6\mathbf1_{3\mid e}\) and \(1+3\mathbf1_{3\mid e}\) distinct roots. Nevertheless \(x\mapsto x^2-2\) bijects their roots in \(\mathbb Z/n\) for **every** positive \(n\). Away from three, \(Q(y)\) is invertible at every solution and the inverse is \(x=3/Q(y)\). At three both rational residue roots are simple and lift uniquely through all powers. Apply CRT. An observer restricted to all integer moduli will therefore miss the index 27 that the cubic residue fields reveal.

**Reproduce** with `python3 -B septic_check.py` here. The test prints the first split primes, counts at the Fermat primes and sevenfold moduli, checks all odd-level translation/slope projections in its finite range, and checks the index directly by an integer determinant.
