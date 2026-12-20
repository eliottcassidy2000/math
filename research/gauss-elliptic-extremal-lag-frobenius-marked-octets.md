# Two square marks rule out a Frobenius pattern on the extremal lag quotient

[Euclid's dihedral quotient polynomial](https://github.com/eliottcassidy2000/abstract-structures/commit/ccaff5e4cdbf08d5152e4f731c71793b6185bbeb) has generic eight-point fibers, and all named points lie in \(\mathbb F_{p^2}\). [Hadamard's class-number count](https://github.com/eliottcassidy2000/math/blob/b57acaac197745715aedc03bda0a8b661a3742cf/research/hadamard-elliptic-tournament-zero-lags-class-number-and-descent.md) counts the completely split fibers when \(p\equiv7\bmod8\). The following read distinguishes why a rational unmarked value fails to lift, and excludes an entire pair of quadratic signs.

Let \(B\in\mathbb F_p\) be a root of the generic quotient polynomial, excluding \(B=\pm8\). For a named point \(h\) set \(U=h-1/h,\ V=h+1/h\). The dihedral maps \(a(h)=-h,\ b(h)=1/h,\ c(h)=(h+1)/(h-1)\) act freely on the octet. Write \(X_\pm=U\pm4/U\); their squares are \(B\pm8\). The first two generators both negate \(U\) and both \(X_\pm\); the third sends \(U\) to \(4/U\), fixes \(X_+\), and negates \(X_-\). Frobenius commutes with the group action, so if \(h^p=g(h)\), then \(h^{p^2}=g^2(h)\). Hence the unique \(g\) has order at most two. The square marks give:
\[
\begin{array}{c|c}
(\chi(B+8),\chi(B-8)) & \text{possible }g\\\hline
(+,+)&1,ab\\
(-,-)&a,b\\
(+,-)&c,abc\\
(-,+)&\textrm{impossible}
\end{array}
\]
In the last line the only two group elements are \(ac,bc\), which have order four because \(cac=b\). In particular **if \(B-8\) is square, \(B+8\) must also be square** at every rational generic root. The rule uses the quadratic-extension bound, not separate coefficient cancellation.

The remaining binary distinctions can be made on the named chart:
* In the first row \(U\) is rational, and \(V^2=U^2+4\). Frobenius is the identity precisely when \(U^2+4\) is square. Otherwise \(g=ab\). This test is independent of which of the two rational \(U^2\) values was chosen: the other one is \(16/U^2\), and the two \(V^2\)'s differ by a square factor.
* In the second row \(U\) changes sign; \(V\) changes sign for \(a\) and remains fixed for \(b\). Again \(V^2\in\mathbb F_p\), and its square character distinguishes the two possibilities on that named chart. Conjugating by the marked isogeny exchanges them.
* In the third row \(V^p/V=2/U\) for \(c\), and \(-2/U\) for \(abc\), as follows by adding the two reciprocals of the transformed \(h\). The ratio is defined since \(V=0\) is exceptional.

Consequently a rational octet splits into eight linear factors precisely in the identity case; all other rational octets split into four irreducible quadratics. An irreducible quadratic factor in the quotient instead combines two nonrational octets and gives eight irreducible quadratics of the named polynomial, since Frobenius exchanges the fibers. Forgetting the sign on a rank-two pairing has an exact arithmetic price here: the two square marks read only the abelianized action, while the named comparison detects the central involution. This is a finite-field decomposition result, not a statement about BSD.
