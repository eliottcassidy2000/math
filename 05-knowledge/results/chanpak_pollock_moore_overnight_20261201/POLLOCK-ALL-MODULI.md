# Every modulus for the five-site bounded-edit Pollock gap

**Theorem.** For every integer \(h\ge1\), \(m\ge1\), and \(r\bmod m\), two sums of five positive tetrahedral numbers have lower height \(H\equiv r\bmod m\), difference \(h\), and equal index sums and square sums. Their ten indices can be distinct, and their matched displacements are \((1,1,2,-1,-3)\). The construction gives \(H=O((m\sqrt h+m^2)^3)\), hence \(O_m(h^{3/2})\) for each fixed modulus, optimal in the bounded-edit model. The earlier [first-25-prime bank](POLLOCK-MARKED.md) retains a stronger dependence on \(m\) in its own range; this theorem has no restriction on the prime support of \(m\).

Set \(F(z)=(z^3-z)/6\) and begin with Chart B from the earlier note:
\[
 X=(-2a-c-3,\,2a-2,\,a+2c-1,\,2a+3c+1,\,0),\quad
 Y=X+(1,1,2,-1,-3),\qquad c=h-3a^2-a.
\]
The gap is \(3a^2+a+c=h\) by cubic expansion. Equal moments and this exact integer gap survive adding a common shift \(t\).

## Regular local addresses at every prime

For \(p\ge5\) let \(P_{h,r}(a,t)=\sum_i[(X_i+t)^3-(X_i+t)]-6r\) over \(\mathbb F_p\). For every \(h,r\bmod p\) we will have an affine zero with nonzero partial in \(t\), except that at \(p=5\) we may instead use a nonzero partial in \(a\). The finite replay directly checks all 93 primes from 5 through 499, taking both partials at 5. For larger primes we prove absolute irreducibility.

Write \(X_i=u_i a+v_i c+w_i\) with
\[
 u=(-2,2,1,2,0),\quad v=(-1,0,2,3,0),\quad w=(-3,-2,-1,1,0),\quad d=u-v.
\]
If the cubic in \(t\) were reducible over the algebraic closure, it would have a root over \(\overline{\mathbb F}_p(a)\). Its leading coefficient is 5, so a root is integral over \(\overline{\mathbb F}_p[a]\) and lies in that ring. Degree above two makes \(5t^3\) alone the highest-degree term after substitution. Write \(t=\alpha a^2+\beta a+\gamma\), whence \(X_i+t=L_i a^2+B_i a+C_i\) with \(L_i=\alpha-3v_i,\ B_i=\beta+d_i,\ C_i=\gamma+w_i+h v_i\).
The coefficients of \(a^6,a^5,a^4\) give
\[
 K:=\sum L_i^3=5\alpha^3-36\alpha^2+378\alpha-918=0,\quad
 \sum L_i^2 B_i=0,\quad
 \sum(L_i^2 C_i+L_i B_i^2)=0.
\]
Put \(D=\sum L_i^2=5\alpha^2-24\alpha+126\). It is nonzero at roots of \(K\) for \(p\ge500\), since \(\operatorname{Res}(K,D)=94{,}609{,}620=2^2 3^8 5\cdot7\cdot103\). Thus \(\beta\) and \(\gamma\) are determined by \(\alpha,h\). Using \(v_i=(\alpha-L_i)/3\) and \(K=0\) yields \(C_i=C_i|_{h=0}-hL_i/3\). In the \(a^3\) coefficient \(6\sum L_iB_iC_i+\sum B_i^3\) the \(h\)-dependence cancels by \(\sum L_i^2B_i=0\).

Here is the exact elimination certificate (ascending coefficient arithmetic in the replay). At \(h=0\), write \(B_i=B_i^*/D,\ C_i=C_i^*/D^3\), with
\[
 B_i^*=d_iD-\sum_j L_j^2d_j,\qquad
 C_i^*=w_iD^3-D^2\sum_j L_j^2w_j-\sum_j L_j(B_j^*)^2 .
\]
The pseudoremainder of \(E=\sum_i(6L_iB_i^*C_i^*+D(B_i^*)^3)\) on division by \(K\) is \(211410000R\), where
\[
 R=-138271\alpha^2+1035588\alpha-1265418,\quad
 \operatorname{Res}(K,R)=2^2 3^8 5^6\cdot41\cdot70512816313 .
\]
The prefactor is \(2^4 3^6 5^4\cdot29\). Thus no large prime can give a root except \(P=70512816313\), which is prime (the replay does trial division). Modulo \(P\) the monic gcd of \(K,R\) is \(\alpha-21901312608\). It forces \(\beta=63489815368,\ \gamma|_{h=0}=25610620140\). The \(a^2\) coefficient is then \(34076652556+64693377617h\bmod P\), forcing \(h=29618317245\). The \(a^1\) coefficient is then \(17863413857\ne0\). Both values come from \(\sum(3L_iC_i^2+3B_i^2C_i-L_i)\) and \(\sum(3B_iC_i^2-B_i)\), respectively. The constant target \(r\) does not enter any of these comparisons. This excludes the final possible factor for all \(h,r\).

The normalization of the projective closure has genus at most 10 (plane degree at most six). By the [Hasse–Weil bound](https://www.ams.org/journals/bull/1949-55-05/S0002-9904-1949-09219-4.pdf) it has at least \(p+1-20\sqrt p\) rational points. At most 6 geometric points lie above infinity and at most 30 above the vanishing of \(\partial_t P_{h,r}\), by the corresponding intersection divisors, pulled back to the normalization. The derivative is a nonzero polynomial of degree at most five and cannot share the absolutely irreducible degree-six curve. The lower bound minus 36 is positive for \(p\ge500\), proving the required regular affine seed.

## Assemble the integers

At every \(p\ge7\) dividing \(m\), prescribe \(a\bmod p\) using its regular seed, and lift \(t\) to the desired prime power after choosing \(a\). At \(p=5\), when \(\partial_aP\) rather than \(\partial_tP\) is the unit, lift \(a\) to \(5^e\) holding the seed \(t\) fixed mod \(5^e\). Otherwise proceed as at the other odd primes. Thus we prescribe \(a\) modulo a CRT period \(A\le m\). Choose \(a\) in that progression within \(O(A)\) of the positive real root of \(3a^2+a=h\). The ten affine forms in \(a,c\) for \(X,Y\) are pairwise distinct. After substituting \(c=h-3a^2-a\), each equality is a nonzero polynomial of degree at most two, so at most 90 integers \(a\) are excluded. Trying 91 nearby representatives of the progression still gives \(|a|=O(\sqrt h+A)\) and \(|c|=O(A\sqrt h+A^2)\).

Choose the parity of \(t\) so that \(\sum(X_i+t)\) is even. Increasing \(t\) by \(2^{j+1}\) changes the tetrahedral height by \(2^j\) times a unit mod 2: the sum of the five derivative factors after expansion is \(\sum_i(X_i+t)+5=1\bmod2\). At 3 the step \(3^{j+1}\) changes it by \(3^j\) times a unit mod 3 since the corresponding factor sum is \(-5\bmod3\), and the three multiples of the step lift all trits. These inductions start at \(j=0\). CRT combines all the \(t\) conditions with period at most \(6m\) (include parity even when \(2\nmid m\)). Choose a representative within a period above the threshold for \(X_i+t,Y_i+t\ge2\). The resulting height is \(O((A\sqrt h+A^2+m)^3)\), as asserted. For each fixed \(m\) the lower bound \(H+1\gg h^{3/2}\) already proved in the [bounded-edit theorem](POLLOCK.md) applies.

This still solves **gap plus residue**, not a prescribed lower integer. The Hasse–Weil step supplies modular starting points; taking their integer representatives does not make the size of a particular witness arbitrary.

Replay: **node pollock-all-primes-replay.js**.
