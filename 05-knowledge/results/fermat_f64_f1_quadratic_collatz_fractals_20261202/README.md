# Three kinds of recursion near −7, 5, −1: signed Collatz, Fermat circles, and F64

This extends the [signed Collatz clock](../farey_collatz_residue_repairs_20261201/README.md), [Fermat signed residue work](../fermat_signed_collatz_triangle_probe_20261202/TABLES.md), [the F64/Fano bridge](../ternary_integer_returns_20261029/RANKS_AND_CONNECTIONS.md), and [the 63 intersection](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md). We distinguish rational and local dynamics, prescribed parity words and actual integer trajectories, and multiplicative monoids and additive incidence.

## 1. The rational three-cycle has a computable 3-adic fractal

For \(f(z)=z^2-29/16\) the [rational cycle](https://arxiv.org/abs/math/9512217) is \((-7/4,5/4,-1/4)\). Set \(4z=-1+6u\); the conjugate is
\[
T(u)=\frac{3u^2-u-2}{2},\qquad -1\mapsto1\mapsto0\mapsto-1.
\]
On \(\mathbb Z_3\), \(T(u)-T(v)=(u-v)(3(u+v)-1)/2\) proves it is an isometry, and \(T(u)\equiv u-1\bmod3\). Its reduction is a permutation on every \(3^n\). Direct composition gives
\[
T^3(u)-u=\frac{27}{128}u(u-1)(u+1)
 (-16+36u+132u^2-117u^3-108u^4+81u^5).
\]
The last factor is a 3-adic unit. Let \(a\in\{-1,0,1\}\) be the root in the residue class of \(u\bmod3\), and \(r=v_3(u-a)\). The first return displacement has valuation \(r+3\). This is why the global reduction already returns after three steps through modulus \(3^4=81\), not merely \(3^3\).

We use the elementary odd-prime lifting fact: if \(F(x)-x\in p\mathbb Z_p[x]\), then whenever \(e=v_p(F(x)-x)<\infty\) one has \(v_p(F^p(x)-x)=e+1\). To see it, write \(\delta=F(x)-x\), \(b=F'(x)-1\), and induct in \(i\) using Taylor to get \(F^i(x)-x\equiv i\delta+\binom i2 b\delta\bmod p^{e+2}\); for \(i=p\), the second term is divisible by \(p^{e+2}\). Iterates keep the same coefficientwise identity modulo \(p\). Thus the period of \(u\bmod3^n\) under \(T\) is \(3^{1+\max(0,n-r-3)}\), with the \(r=\infty\) case period 3. Equivalently one can use the usual small-circle splitting/growing proof.

Consequently at \(n\ge4\) the **complete** cycle count is 27 cycles of length 3, and 18 cycles of each length \(9,27,\ldots,3^{n-3}\) (empty range for \(n=4\)). The 81 residues near the three exact roots yield the former; for \(1\le r<n-3\) the shell contains \(2\cdot3^{n-r}\) residues of period \(3^{n-r-2}\). For \(n\le4\) all cycles have length 3. Every other \(3\)-adic point has reductions of unbounded period, so there is only one actual periodic orbit on this \(\mathbb Z_3\) chart.

## 2. The same rational cycle treats 5, 7, and 17 differently

The multiplier of \(H=T^3\) at any of the three roots is
\[
\lambda=(-7/2)(5/2)(-1/2)=35/8.
\]
At 5 and 7 the three residue disks are genuinely attracting: \(H(a+y)-a\) has first term \(\lambda y\) of valuation \(v_p(y)+1\), and for \(y\in p\mathbb Z_p\) the higher terms have valuation at least \(2v_p(y)\). Every first return improves precision by at least a digit, and exactly a digit once \(v_p(y)\ge2\).

At 17, \(\lambda\equiv-2\), of order 8, and \(v_{17}(\lambda^8-1)=1\). The quadratic coefficient of \(H^8(a+y)-a\) is divisible by 17, since it is the quadratic coefficient of \(H\) times \(\lambda^7(1+\lambda+\cdots+\lambda^7)\). Thus for \(v_{17}(y)=r\ge1\), \(v_{17}(H^8(a+y)-a-y)=r+1\). In the scaled coordinate of a root residue disk, \(H^8\) is coefficientwise the identity modulo 17, so the previous lifting argument applies. A nonzero shell requires a multiple of 8 returns by the primitive multiplier at the first distinguishing digit. Within the union of the three marked residue disks modulo \(17^n\) there is **one 3-cycle and two cycles of each length \(24\cdot17^j\), \(0\le j\le n-2\)**. Indeed the shell at depth \(r<n\) has \(3\cdot16\cdot17^{n-r-1}\) points. This is not a statement about all other residue disks at 17.

The signed Collatz occurrences of 5 and 17 are separate, but the match has a testable refinement: 5 is an attracting multiplier prime for this rational cycle, while the Fermat prime 17 gives octuple transverse returns. Neither match identifies the rational period-three orbit with an integer Collatz orbit.

## 3. A contrasting signed Collatz return and a Fermat prefix

For the shortcut \(3x-1\) map (odd step \((3x-1)/2\), even step \(x/2\)), the familiar positive cycles through \(1,5,17\) have \((\ell,c)=(1,1),(3,2),(11,7)\), where \(c\) counts odd steps. Reflection gives the negative \(3x+1\) cycles. Their return gaps \(2^\ell-3^c\) are \(-1,-1,-139\). Do not interpret the three displayed entries as a complete classification of integer cycles. Once the parity word is fixed, the affine return on \(\mathbb Z_3\) contracts distances by \(3^{-c}\) and has one fixed point. This is the opposite of the neutral, splitting quadratic return. The fixed-word calculation does not assert that all nearby positive integers repeat the parity word.

For \(F_j=2^M+1,\ M=2^j,\ j\ge1\), the actual \(3x-1\) trajectory has a long forced initial word:
\[
x_i=3^i2^{M-i}+1\quad(0\le i\le M).
\]
For \(i<M\), each \(x_i\) is odd and the next shortcut odd step has this form; \(x_M=3^M+1\) is even. One additional step yields \(Y_j=(3^M+1)/2\), which is odd as \(M\) is even. Thus \(v_3(Y_j-1/2)=2^j\) exactly. Modulo 63 it gives \(5\) if \(j\) is odd and \(41\) if \(j\) is even: modulo 9 the residue is always 5, and modulo 7 the exponent alternates between 2 and 4 modulo 6. This is an exact shift from the Fermat binary exponent to a ternary precision, not a primality or Collatz-basin test. Direct finite controls through \(j=10\) distinguish that: the first hits of the displayed cycle representatives are \(1,5,17,17,17,17,17,1,1,5,5\) respectively from \(j=0\) onward.

## 4. What the F1 shadow remembers, and what the additive chart restores

In the monoidal viewpoint on the [field with one element](https://arxiv.org/abs/0903.2024), retain \(0\) and the multiplication monoid \(C_{63}\) of \(\mathbb F_{64}\). This means a pointed monoid, not a literal field having one element; it does not reconstruct addition without extra data. Choose a primitive generator. Frobenius acts on exponents by \(e\mapsto2e\), conjugate to \(x\mapsto2x+1\bmod63\) by \(e=x+1\). The orbit of \(x=0\) closes at the sixth step. On \(\mathbb F_{64}^\times\), the Frobenius cycle counts at lengths \(1,2,3,6\) are \(1,1,2,9\), from the subfields \(\mathbb F_2,\mathbb F_4,\mathbb F_8\).

This extends literally along the Chan–Pak chain. Write \(G_n=\mu_{7\cdot3^n}\) in the algebraic closure of characteristic 2 and connect \(G_n\to G_{n-1}\) by cubing. In exponent coordinates these are cyclic reductions. On elements with 3-primary order exactly \(3^n\), for \(n\ge2\) the order of Frobenius is \(2\cdot3^{n-1}\), by \(v_3(4^m-1)=1+v_3(m)\) and \(\operatorname{ord}_7(2)=3\). There are exactly \(14\cdot3^{n-1}\) such elements, hence **seven** top-level orbits. For \(n\ge3\) each top orbit downstairs has one top orbit upstairs of triple the length. At the \(21\to63\) step, the order-three part first enters this uniform phase: one downstairs 2-cycle lifts to a 6-cycle and the two downstairs 6-cycles each split into three 6-cycles. This contrasts with the quadratic cycle's 18 shells per level. It is a shared recursion in residue spaces, not a proof of a tournament obstruction.

To restore incidence, write \(\mathbb F_{64}=\mathbb F_4\mathbb F_8\). Points of \(\mathrm{PG}(2,4)\) are \(C_{63}/C_3\), and one projective line is the nonzero trace-zero classes for \(\mathrm{Tr}_{64/4}(z)=z+z^4+z^{16}\). With a root \(\alpha\) of \(X^6+X+1\), \(\alpha\) primitive, the line has exponent set \(D=\{3,6,7,12,14\}\bmod21\), verified by multiplication; it is a \((21,5,1)\) difference set. Doubling permutes \(D\), while tripling maps it to \(\{0,9,15,18\}\), losing one point. The old three Fano sheets are the three exponent classes modulo 3: this line meets one sheet in three points and each other sheet in one. Its three points in the subgroup sheet become \(\{1,2,4\}\) upon dividing their exponents by 3; cubing sends that set to \(\{3,5,6\}\bmod7\). The additive trace is additional information not supplied by the pointed monoid alone.

## 5. Pure Fermat levels versus the cubic mixed level

At quadratic stages of the binary-degree field tower, the relative norm-one group has size \(F_j=2^{2^j}+1\). Squaring has exact orbit length \(2^{j+1}\) on **every** nonidentity element of this group, even for composite \(F_j\): if its order is odd \(q>1\) dividing \(F_j\), then \(2^{2^j}\equiv-1\bmod q\). In the mixed quadratic stage \(\mathbb F_{64}/\mathbb F_8\), the kernel instead has order 9 and contains a 2-cycle and a 6-cycle besides 1. For the next quadratic step \(\mathbb F_{4096}/\mathbb F_{64}\) the kernel has order \(65=4^3+1=5\cdot13\); more generally at degrees \(6\cdot2^j\to12\cdot2^j\) its order factors as \((x+1)(x^2-x+1)\), \(x=2^{2^{j+1}}\). Thus the field tower continues whether or not there are further Fermat primes. The preceding [octonion \(63/65\) calculation](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md) meets here the two adjacent group orders \(|\mathbb F_{64}^\times|=63\) and the next norm kernel size 65. Neither observation makes a finite-field characteristic-two reduction of the rational map (whose denominator is 16) legitimate.
