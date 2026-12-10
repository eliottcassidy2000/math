# Four-slot relative offsets have a heavy-tailed origin count

**PROVED, exact dyadic model.** Fix integer offsets \(\delta_i\) for four half-centered tetrahedral indices. At modulus \(R=2^k\), \(k\ge5\), call a target residue \(N\) eligible if there is a common origin \(c\) satisfying
\[
 \sum_{i=1}^4 f(c+\delta_i)\equiv 3N\pmod R,\qquad f(x)=4x^3-x .
\]
Write \(J_k(N)\) for the number of origins modulo \(R\). For even offset sum, exactly \(R/4\) targets are eligible and each has four origins. For odd offset sum, the eligible density tends to \(1/24\). On uniformly sampled eligible targets the origin count converges to the distribution
\[
 \Pr(J=16)=\frac34,\qquad
 \Pr(J=32\cdot2^r)=\frac{3}{16}\,4^{-r}\quad(r\ge0).
\]
In the odd case the finite mean tends to 24 but the second moment is \(96k+O(1)\). The constants do not depend on the offsets. This is a local phase result; even though [growing phases can be prescribed in the analytic result](https://github.com/eliottcassidy2000/math/commit/88f9545777b0badd0bfd2c431384648a51c31eaa), counting origins here does not count positive representations.

## Reduce to one regular branch and one square branch

Set \(S=\sum_i\delta_i\), \(Q=\sum_i\delta_i^2\), and \(C=\sum_i f(\delta_i)\). Direct expansion gives \(\sum f(c+\delta_i)=C+4H(c)\), with
\[
 H(c)=4c^3+3Sc^2+(3Q-1)c .
\]
First require \(3N\equiv C\bmod4\), and then solve \(H(c)=t\bmod 2^{k-2}\) for \(t=(3N-C)/4\). If \(S\) is even then \(Q\) is even, \(H\) is the identity mod 2 and its derivative is odd. This makes it a permutation at every depth, and each solution modulo \(2^{k-2}\) has four representatives modulo \(R\).

If \(S\) is odd, \(H'/2\) is an integral polynomial, permutes mod 2 and has odd derivative. Let \(\alpha\) be its unique zero in \(\mathbf Z_2\); set \(U=12\alpha+3S\), which is odd. Then
\[
 H(\alpha+u)=H(\alpha)+Uu^2+4u^3 .
\]
For \(u=2y\), this is \(H(\alpha)+4U\,w(y)^2\) with \(w(y)=y(1+8y/U)^{1/2}\), using the root congruent to one mod 4. This is an isometry: write the root as \(1+4z\) with \(z+2z^2=y/U\), a digit-by-digit permutation, and compare \(w(y)-w(y')\) to \(y-y'\). For \(u=1+2y\), the change from \(H(\alpha+1)\) is \(4J(y)\) where
\[
 J(y)=(U+6)y+(U+12)y^2+8y^3 .
\]
It is zero mod 2, with odd derivative, so each input parity maps bijectively to \(2\mathbf Z_2\), with the corresponding depth shift. The two target branches are disjoint already modulo 2 in \(t\), since \(H(\alpha+1)-H(\alpha)=U+4\) is odd.

## Finite fiber counts and the limiting distribution

Put \(m=k-4\). The regular branch has \(R/32\) eligible targets and exactly 16 origins each: for \(H\) it is one coset mod 8 and has four solutions per fiber modulo \(2^{k-2}\), then four further lifts modulo \(R\). The critical branch has one eligible target per square \(s\bmod 2^m\), including zero. Its origin count is
\[
      8\,\#\{z\bmod 2^m:z^2=s\}.
\]
The factor eight comes from \(y\) being specified modulo \(2^{k-1}\) while its square is only tested modulo \(2^{k-4}\). There are \(2^m/6+O(1)\) square residues mod \(2^m\): classify by their even valuation and the odd unit condition \(1\bmod8\), with the final one or two depths and zero contributing only \(O(1)\). The total eligible count is therefore \(R/24+O(1)\).

For \(0\le2r\le m-3\), there are \(2^{m-2r-3}\) square residues of valuation \(2r\). Each has \(4\cdot2^r\) square roots mod \(2^m\), by reducing to an odd square at depth \(m-2r\), where exactly four roots occur. Thus these targets have \(32\cdot2^r\) origins. The limiting probabilities follow by dividing by \(R/24+O(1)\); the final depths have vanishing probability. The mean is exactly \(R/|\{N:J_k(N)>0\}|\), since every origin maps to one target.

Each of the \(m/2+O(1)\) nonterminal valuation layers contributes
\[
 \frac{2^{m-2r-3}(32\cdot2^r)^2}{R/24+O(1)}
       =192+O(2^{-m})
\]
to the conditional second moment. The regular branch and the terminal layers contribute \(O(1)\); at a terminal square the number of roots is \(O(2^{m/2})\). This gives \(96k+O(1)\). In particular, an average of 24 origins conceals logarithmically increasing collision energy; the local square branch is responsible for all of that growth.
