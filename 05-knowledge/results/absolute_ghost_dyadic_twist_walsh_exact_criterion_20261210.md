# Exactly when one hidden dyadic bit can ride a Frobenius swap

The [116-root dyadic construction](https://github.com/eliottcassidy2000/math/commit/26281e24cba5eb10d4138b3004312da9778f5355) and [Shannon's independent twisted cube](https://github.com/eliottcassidy2000/math/commit/837b10b2435c4772d724ea8a40f0f3428650cdd6) use a lift in one coordinate that depends on another. In the single-hidden-bit class below there is an exact rule: **nonlinear lift choices never beat one bilinear carry.** The obstruction uses the actual missing supports, not just the Frobenius period of either axis.

Work in odd characteristic \(p\), with field size \(Q\). Choose a hitting set with dyadic critical order \(2^a\), \(a\ge3\), where \(v_2(r)=a-1\), and
\[
Q\equiv 1+2^{a-1}\pmod{2^a}.
\]
The remaining \(d\) critical orders \(L_j=q_j^{v_{q_j}(r)+1}\) are at distinct odd primes, with \(Q\equiv(-1)^{e_j}\pmod{L_j}\), \(e=(e_j)\in\{0,1\}^d\) of even parity. Take \(u\) primitive of order \(2^a\), \(\zeta_j\) primitive of order \(L_j\), and choose the common scalar \(z\) by \(z^{Q-1}=\prod_{e_j=1}\zeta_j\). We consider arbitrary Boolean \(h\) in the following cube class:
\[
\alpha_{x_0,x}=z\,u^{\,x_0+2^{a-1}h(x_0,x)}
                  \prod_{j=1}^d\zeta_j^{x_j},
\qquad
(x_0,x)\in\{0,1\}^{d+1}.
\]
Each even-parity address has multiplicity 1; each odd address has multiplicity \(p-1\). The observed \(r\)-th powers do not depend on \(h\) and give nonzero \(G_r\) by the alternating product. The task is to satisfy the missing powers and make the multiset rational. If the chosen set is minimum, its size is precisely the geometric minimum.

For each **odd** missing index \(b\), define \(J_b=\{j:L_j\mid b\}\) among the chosen axes. Every such \(J_b\) is nonempty by the hitting property. Then an admissible \(h\) exists **if and only if** some \(j_*\) satisfies
\[
e_{j_*}=1,\qquad
J_b\ne\{j_*\}\ \ \text{for every odd missing }b.
\]
In that case the single bilinear choice \(h(x_0,x)=x_0x_{j_*}\) works. Even missing indices impose no extra lift restrictions in this class.

## Frobenius and fiber constraints

Frobenius fixes \(x_0\), translates \(x\) by \(e\) on the Boolean cube, and acts on the raw dyadic bit via
\[
h(x_0,x+e)=h(x_0,x)+x_0 \pmod2.
\]
This follows by multiplying the raw exponent by \(1+2^{a-1}\). The chosen scalar gives exactly the indicated odd-coordinate flips, and the even parity of \(e\) preserves the multiplicities.

If \(b\) is even, the extra sign \(u^{2^{a-1}h}\) disappears under \(b\)-th power. At least one hit direction collapses (the dyadic direction collapses whenever \(2^a\mid b\)). The usual alternating cube therefore makes all \(b\)-power fibers zero in characteristic \(p\).

If \(b\) is odd, the raw dyadic four labels from the pair \((x_0,h)\) remain distinct. Odd coordinates outside \(J_b\) also remain distinct after \(b\)-th power, and those in \(J_b\) disappear. Therefore each \(b\)-power fiber sum vanishes exactly when, for fixed \(x_0\) and all coordinates outside \(J_b\), the alternating sums over the subsets \(h=0\) and \(h=1\) both vanish over \(\mathbb F_p\). Their total already vanishes because \(J_b\ne\varnothing\). Since \(p\) is odd, the two constraints are equivalent to
\[
 \sum_{x_{J_b}}(-1)^{\sum_{j\in J_b}x_j}s_{x_0}(x)=0,
 \qquad s_{x_0}(x)=(-1)^{h(x_0,x)}.
\]
All these conditions are on the actual fiber multiplicities, so the vanishing of all positive multiples follows.

## Why nonlinear bits do not help

Put \(\chi_A(x)=(-1)^{\sum_{j\in A}x_j}\) for \(A\subseteq\{1,\ldots,d\}\). They form a basis over \(\mathbb F_p\), since the usual Walsh matrix has inverse \(2^{-d}\) times its transpose. The fiber condition for \(b\) says exactly that all Walsh coefficients of \(s_{x_0}\) at \(A\supseteq J_b\) vanish: alternating summation over \(J_b\) keeps precisely those characters. On the layer \(x_0=1\), the Frobenius condition says \(s_1(x+e)=-s_1(x)\), so any nonzero coefficient must also have \(|A\cap\operatorname{supp}e|\) odd. This nonzero function must have at least one such \(A\). Pick \(j_*\in A\cap\operatorname{supp}e\). Since \(A\) contains no forbidden \(J_b\), no odd missing list is \(\{j_*\}\). This proves necessity.

Conversely the singleton character \(\chi_{\{j_*\}}\) meets all fiber and translation conditions for \(x_0=1\); use the constant character on \(x_0=0\). This is exactly the stated bilinear carry. The argument does not assume that \(h\) pairs disappearing directions one at a time: the Walsh constraint already allows all cancellations within every full fiber.

For the example over \(\mathbb F_{29}\) with \(r=4\) and missing \(\{8,6,5\}\), the two odd directions swap. The odd missing index 5 forbids carrying on the 5-direction but leaves the 3-direction free. Adding missing index 3 blocks both directions and defeats every Boolean high-bit twist in this class, even though adding that index does not change the geometric hitting number. This last negative statement concerns the given cube class only, not every possible lift with multiple raw representatives per observed value.
