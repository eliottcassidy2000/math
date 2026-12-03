# Exponential parent pairs, the two integral shifts, and a septic prime divisor

## The operation graph on ordinary integers

**PROVED.** Alongside the sum and proper product, record a third event with distinguished roles, base \(a\ge2\), exponent \(b\ge2\), and output \(N=a^b\). In the parent graph of fixed \(N\) draw an arrow from the base to the exponent. For the graph over all outputs keep both incidences labelled. This extends the swap-pair convention for commutative operations. The distinction of roles already matters at 16, where the events \(2^4\) and \(4^2\) have the same unordered parent pair. [THM-362, natural operation shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md) · [Fixed-output sum and product components](../integer_decomposition_geometry_20261203/OPERATIONS.md)

Write \(N=A^h\), where \(h\) is the gcd of the positive prime valuations of \(N\) and \(A\) is the unique integer root which is not a proper power. Its complete exponential parent list is
\[
 (A^{h/b},b),\qquad b\mid h,\ b\ge2.
\]
Across outputs the graph retaining only the base incidence splits into components \(A^m\), with \(A\) fixed and \(m\ge1\). Edges are exactly divisibility of indices, and its transitive reduction multiplies the index by one prime. This follows by factoring both sides of \((A^j)^b=A^m\). Each base incidence is already a proper-divisor incidence of its value. The other incidence is a divisor incidence precisely when every prime dividing \(b\) divides \(a\): sufficiency follows from \(v_q(b)\le b\) and \(v_q(a^b)\ge b\). Thus the exponent port of \(3^2\) contributes a genuinely different parent.

For prime \(p>7\), outputs \(p,2p,7p\) have no proper power events. The old strict parent graphs have respectively only sum pairs, a unique three-vertex mixed component through \(2,p\), and a unique four-vertex mixed component through \(7,p\). At \(p^2\) there is the product loop at \(p\) under the weak convention and the directed power event \(p\to2\). If used as *indices*, the same \(p,2p,7p\) occur in two commuting diamonds, \((A^p)^r=(A^r)^p\) for \(r=2,7\). At \(p=2\) or 7 the coincident prime factors give a chain in place of a diamond.

**The 7,8,9 boundary of operand reversal.** Among distinct integers \(2\le a<b\), the only pairs with \(|a^b-b^a|<17\) are \((2,3),(2,4),(2,5)\), with magnitudes 1,0,7 respectively. Thus the reversed parent arrows at successive outputs \(8=2^3,9=3^2\) supply the unique unit gap; the next nonzero reversal magnitude is exactly seven. At \(a=2\), inspect \(b=3,4,5,6\), after which \(2^b-b^2\) increases since its forward difference is \(2^b-2b-1>0\). For \(a\ge3\) and \(b\ge a\), the ratio \(a^b/b^a\) increases with \(b\), since \(a(1+1/b)^{-a}>a/e>1\). At \(b=a+1\) the gap is exactly 17 for \(a=3\) and exceeds \(a^a(a-e)>17\) when \(a\ge4\). At equality of the operands all swaps give the same event. This classification only uses reversed operands and requires no theorem about arbitrary consecutive perfect powers.

## Exactly two shifts put both degree maps into the ordinary divisor graph

Let \(D_0=2,D_1=X,D_{j+1}=XD_j-D_{j-1}\), so \(D_j(z+z^{-1})=z^j+z^{-j}\) and \(D_i\circ D_j=D_{ij}\). Fix an integer \(x\ge3\), and put \(t_j=D_j(x)\). Trace exchanges addition and multiplication with an explicit missing term: \(t_m t_n=t_{m+n}+t_{|m-n|}\), in particular \(t_{2n}=t_n^2-2\). This is the same polynomial pairing the two septic root sets. [Golden septic and the common splitting field](../golden_septic_paley_pollock_20261203/README.md)

**PROVED.** Exactly \(c=2,-1\) satisfy \(x-c\mid D_j(x)-c\) for both \(j=2,7\) and all integral \(x\ge3\) with \(x\ne c\). Polynomial division reduces the requirement to \(D_j(c)=c\), since arbitrarily large \(x-c\) would otherwise divide a fixed nonzero remainder. The doubling equation gives \((c-2)(c+1)=0\) and both values satisfy the seventh-degree equation. Furthermore for \(d=\gcd(m,n)\) and positive indices,
\[
\begin{aligned}
\gcd(t_m-2,t_n-2)&=t_d-2,\\
\gcd(t_m+1,t_n+1)&=
\begin{cases}t_d+1& v_3(m)=v_3(n),\\
\gcd(3,t_d+1)&v_3(m)\ne v_3(n).
\end{cases}
\end{aligned}
\]
Thus **either pair of doubled and septupled children recovers the full parent** on its own rail: the gcds for \(2n,7n\) are \(t_n-2\) and \(t_n+1\), respectively.

**Proof.** Replace \(x\) by \(t_d\) and reduce to coprime indices \(M,N\). In characteristic \(\ell\) choose a nonzero \(z\) with \(z+z^{-1}=x\). A simultaneous prime divisor of \(D_M(x)-2,D_N(x)-2\) forces \(z^M=z^N=1\), hence \(z=1\) and \(x=2\) in the residue field. Factor out \(x-2\) from both values. Their polynomial quotients at 2 are \(D'_M(2)=M^2\) and \(D'_N(2)=N^2\), by differentiating the recurrence at 2. Thus the two quotients are coprime.

For the second shift a shared prime forces \(z^{3M}=z^{3N}=1\), hence \(z^3=1\). Away from characteristic three, \(z,z^M,z^N\) all have exact order three and \(x=-1\). In characteristic three, \(z=1\) gives the same \(x=-1\). When neither index is divisible by three, divide the polynomials by \(x+1\). Their values at −1 are \(D'_j(-1)=\pm j\), by differentiating \(D_j(2\cos t)=2\cos(jt)\) at \(t=2\pi/3\). The two quotients again are coprime. If one index is a multiple of three, only the prime three can be shared and it is shared precisely when \(x=-1\pmod3\). Writing the multiple as \(3j\), the number \(w=D_j(x)\) is then −1 mod 3, and \(D_3(w)+1=w^3-3w+1=3\pmod9\), giving the exact exponent. This proves both formulas. For context on cyclotomic factorization of integer divisibility sequences see [Koshkin](https://www.mathstat.dal.ca/FQ/Papers/57-1/koshkin01212019.pdf).

For \(x=3\), the values at indices 7,8,9 are 843,2207,5778. On the plus-one rail their three pairwise gcds are 4,1,1 in the order (7,8), (7,9), (8,9). On the minus-two rail all three are 1. At 7 and 21 the two rails instead give 841 and 1, respectively. Among the PPVW threshold labels \(5,7,9,13,21\) the respective 3-adic valuations are \(0,0,2,0,1\); their role in this gcd formula only uses their value as *indices*.

## How the prime divisors distinguish the two branches

**PROVED.** Put \(u=(3+\sqrt5)/2=\phi^2\), \(t_n=u^n+u^{-n}=L_{2n}\), and write \(F_n,L_n\) for Fibonacci and Lucas numbers. For every prime index \(p>7\) define
\[
 Q_p=\frac{L_{7p}}{29 L_p}
     =\frac{E(t_p)}{29}
     =u^{-3(p-1)}\Phi_{7p}(u),\qquad E(X)=X^3+X^2-2X-1 .
\]
Indeed \(E(z+z^{-1})=z^{-3}\Phi_7(z)\). Binet for odd indices gives \(L_{7p}/L_p=E(t_p)\), while \(E(3)=L_7=29\). The composition identity \(\Phi_7(z^p)=\Phi_7(z)\Phi_{7p}(z)\) proves the last equality. The cyclotomic expression is an algebraic integer fixed by conjugation \(u\mapsto u^{-1}\), so \(Q_p\) is a positive rational integer. The two shifted returns have exact factorizations
\[
 t_{2p}-2=5(L_pF_p)^2,\qquad
 t_{7p}-2=(29 L_p Q_p)^2.
\]

For a prime \(\ell\) reduce \(u\) by choosing either root of \(X^2-3X+1\) in an algebraic closure of its residue field. The two choices have the same order. For \(\ell\ne2,5\) write \(\epsilon_\ell=(\ell/5)\); Frobenius sends \(u\) to \(u^{\epsilon_\ell}\).

* Each \(\ell\mid F_p\) has order **\(2p\)**. Indeed \(t_p+2=5F_p^2\) gives \(u^p=-1\), and \(u=-1\) would require \(\ell=5\). Neither 2 nor 5 divides \(F_p\), by the periods of Fibonacci zeros modulo 2 and 5 (indices divisible by 3 and 5). Whenever such a prime lies on the septic translation locus \(7\mid\ell-\epsilon_\ell\), it splits completely: \(2p\) divides \((\ell-\epsilon_\ell)/7\). Every such prime is good, since \(u\bmod7\) has order 8.
* Each \(\ell\mid Q_p\) has order **\(7p\)**, with the sole exception of one factor 29 for \(p=29\). In characteristic prime to \(7p\), a root of \(\Phi_{7p}\) has exact order \(7p\). In characteristic 7 its roots would have order \(p\), since \(\Phi_{7p}\equiv\Phi_p^6\bmod 7\); the actual \(u\bmod7\) has order eight, since \(t_2=7\) gives \(u^4=-1\). In characteristic \(p\) the roots have order 7, so \(p\) must divide \(E(3)=29\). Direct evaluation of the displayed integer expression modulo \(29^2\) shows \(v_{29}(Q_{29})=1\). The orders of \(u\) in characteristics 2 and 5 are 3 and 2, respectively. After removing that one exceptional factor put \(Q_p^*=Q_p/29\) for \(p=29\) and \(Q_p^*=Q_p\) otherwise. Always \(Q_p^*>1\), since \(E(t_p)>u^{3p}\) and \(u>2\).
* Every \(\ell\mid Q_p^*\) actually **splits in the golden quadratic field**. At an inert prime the conjugate of \(\phi\) is \(-1/\phi\), so \(u^{(\ell+1)/2}=\phi^{\ell+1}=-1\). Its order would be even. Thus \(\epsilon_\ell=1\), every such prime is \(1\bmod 14p\), and its septic multiplier is 1. The cyclic torus test for both septics is \(u^{(\ell-\epsilon_\ell)/7}=1\). With the proven exact order this is equivalent to **\(\ell=\epsilon_\ell\pmod{49}\)**. Otherwise the Frobenius on the seven roots is a full 7-cycle.

**A forced full seven-cycle for 20 of the 24 prime residue classes modulo 56.** If a prime index \(p>7\) is outside \(\{\pm1,\pm5\}\bmod56\), some prime divisor of \(Q_p^*\) has exact golden order \(7p\) and acts by a full seven-cycle on the roots of *both* septics. This contains \(p=233\) and \(p=65537\). No large prime factorization is needed.

To prove this, a completely split prime divisor of \(Q_p^*\) must be 1 modulo 49. Thus \(Q_p^*\ne1\bmod49\) forces an irreducible septic at some prime divisor. More precisely, since each prime divisor is 1 modulo \(14p\), multiplication modulo \(98p\) gives the additive law
\[
 \sum_{\ell\mid Q_p^*} v_\ell(Q_p^*)\frac{\ell-1}{14p}
 \equiv \frac{Q_p^*-1}{14p}\pmod7.
\]
The normalized right side is **+1 at \(p=233\)** and **−1 at \(p=65537\)**. On the left, each completely split divisor contributes zero. A nonzero residue gives a certificate of a full seven-cycle accounting for prime factors with multiplicity. The recurrence for traces modulo 49 returns to \((2,3)\) after 56 steps, giving the full table below by integer arithmetic.

| \(p\bmod56\) | \(Q_p\bmod49\) |
|---|---:|
| \(\pm1,\pm5\) | 1 |
| \(\pm3,\pm23\) | 15 |
| \(\pm9,\pm11\) | 29 |
| \(\pm13,\pm25\) | 36 |
| \(\pm15,\pm19\) | 43 |
| \(\pm17,\pm27\) | 8 |

For \(p=29\), removing 29 changes 8 to 29 modulo 49 and still forces the cycle. The argument proves a sufficient test. At \(p=61\), a class with \(Q_p=1\bmod49\), the prime 1709 dividing \(Q_p\) nevertheless gives a seven-cycle.

**Two useful examples.** At \(p=23\), the double branch has \(F_{23}=28657\), a prime splitting completely; its septic partner on the septuple branch includes 1289, where the polynomial is irreducible. At \(p=31\), the prime 18229 dividing \(Q_{31}\) splits completely even though the same \(Q_{31}\) is forced to contain a full-seven-cycle prime. At the requested index 65,537, the prime 1,991,014,061 equals \(4340\cdot458759+1\). Modular powering gives \(u\) exact order 458,759 there and seven divides 4,340. Thus it divides \(Q_{65537}\) and splits both septics; the nonzero residue −1 forces a different prime divisor of the same integer to act by a seven-cycle. These cases distinguish a specific prime factor from the whole integer. The same starting indices 233 and 65,537 enter the Chan–Pak witnesses with independently verified rooted counts. The prime-divisor theorem uses those numbers as indices: it supplies no actual arc flip or tournament realizability assertion.

Run `python3 -B operations_check.py` in this directory to check the power events, both gcd laws on finite grids, the full residue table, primitive orders and direct septic root counts in the examples.

## Doubling the base trace exposes a second primitive factor

**PROVED.** Use the paired septics' two integral traces 3 and 7 as the initial points for the same exponent graph. For every prime index \(p>7\),
\[
  \frac{E(D_p(7))}{E(7)}
  =Q_p R_p,\qquad
  R_p=\frac{F_{7p}}{13F_p}
      =\frac{E(-t_p)}{-13}
      =u^{-3(p-1)}\Phi_{14p}(u).
\]
In particular the sevenfold branch based at the doubled index detects a second, disjoint primitive order. Since \(D_p(7)=D_{2p}(3)\), this is the literal switch between initial traces in the two septic equations.

To see the factorization, \(E(-3)=-13\), \(E(7)=377=29\cdot13\), and \(\Phi_{7p}(z^2)=\Phi_{7p}(z)\Phi_{14p}(z)\) for odd \(7p\). Binet's formula at odd indices gives \(F_{7p}/F_p=-E(-t_p)\). As before, reciprocal symmetry makes each normalized factor an ordinary positive integer. Every prime \(\ell\mid R_p\) has exact order \(14p\) for \(u\), except for one factor 13 at \(p=13\). Indeed a root of a cyclotomic polynomial in characteristic dividing its index has order the prime-to-characteristic part, by separating the inseparable powers. At 2 and 7 the actual orders are respectively 3 and 8. In characteristic \(p\) one would need order 14, so \(p\mid E(-3)\) forces 13. Its multiplicity is one by exact reduction of the formula. Put \(R_p^*=R_p/13\) for \(p=13\) and \(R_p^*=R_p\) otherwise. The two primitive parts \(R_p^*,Q_p^*\) are coprime since the same reduced unit cannot have both orders.

Each prime dividing \(R_p^*\) has \(14p\mid\ell-\epsilon_\ell\). Again it splits both septics precisely when \(\ell=\epsilon_\ell\bmod49\). Here inert golden primes are possible, so keep the **signed** residue. If every such prime splits then \((R_p^*/5)R_p^*=1\bmod49\) by multiplicativity. For odd \(p\), \(t_p=-2\bmod5\) gives \(R_p=1\bmod5\). The same trace recurrence gives the full table:

| Positive representatives up to sign modulo 56 | 1 | 3 | 5 | 9 | 11 | 13 | 15 | 17 | 19 | 23 | 25 | 27 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(Q_p\bmod49\) | 1 | 15 | 1 | 29 | 29 | 36 | 43 | 8 | 43 | 15 | 36 | 8 |
| \(R_p\bmod49\) | 1 | 29 | 8 | 36 | 1 | 36 | 29 | 22 | 22 | 43 | 8 | 43 |

**Joint forcing theorem.** For every prime \(p>7\) outside the two classes \(\pm1\bmod56\), at least one prime divisor of the doubled-base integer \(E(D_p(7))/377\) acts by a full seven-cycle on both septics. Its golden order is either \(7p\) or \(14p\). This covers **22 of the 24** invertible prime classes. If \(p=13\), use \(Q_p\); if \(p=29\), the corrected \(Q_p^*\) still suffices. In all other cases at least one of the two residues differs from 1 and forces the conclusion.

At \(p=233\) the two residues are \((29,36)\); at \(p=65537\) they are \((8,22)\). **Each** of these two indices therefore forces **two distinct primes** at which both septics are irreducible, one of order \(7p\), and a second of order \(14p\). The earlier explicit split prime occurs in the same \(p=65537\) integer. The modulus test leaves the two classes \(\pm1\) undecided. For example at \(p=167=-1\bmod56\) both residues equal 1, yet 2,339 divides \(Q_{167}\) and acts as a full seven-cycle.
