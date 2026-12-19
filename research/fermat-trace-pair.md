# The ternary read on two trace-one coordinates

**PROVED.** Put
\[
 k=2^n,\quad m=k/2,\quad Q=2^m,\quad q=Q^2,\quad P=q+1,
 \qquad K=q/2,\quad N=K/k,\quad L=N/2,\qquad n\ge3.
\]
Write \(A_j=\{x\in\mathbb F_{2^j}:\operatorname{Tr}_j x=1\}\)
for the absolute trace-one hyperplane. On \(A_m^2\) define
\[
 D(u,w)=(w,u^2),\qquad
 h(u,w)=\frac u{1+u+u^2w},\qquad
 B(u,w)=u+h(u,w)+h(u,w)^2,
 \qquad \Phi(u,w)=(B(u,w),B(w,u^2)).
\]
Every input pair is allowed, even on the diagonal. Both maps permute this set and commute. The two coordinates in the formula for \(\Phi\) use the *same* rule with a shift of the inputs.

For a binary linear functional \(\ell\) on \(\mathbb F_Q^2\), set
\[
 d=\min\{i\ge0:(1+D^*)^i\ell=0\},\qquad D^*\ell=\ell\circ D .
\]
For **every** starting pair in \(A_m^2\), the infinite binary Hankel rank of \(\ell(\Phi^j(u,w))\), \(j\ge0\), satisfies
\[
 \boxed{\begin{array}{ll}
 d\le1 & 0,\\
 d=2 & 1,\\
 d\ge3,\ P\text{ prime} & 1+(d-2)L,\\
 d\ge3,\ P\text{ composite} & <L .
 \end{array}}                                                     \tag{1}
\]
Thus every nonconstant linear read gives a primality criterion. In particular the **highest** possible rank of one linear read at a prime is \(1+K/2-N\), strictly below the pair space size \(K/2\). A deficiency against that larger size is compulsory even at primes. To exclude a prime one has to beat the corresponding threshold in (1).

The closest mechanisms are the [ternary rank test](fermat-rule90-tripling.md), the [oriented two-term state](fermat-double-sign.md) and the [Pythagorean spine](fermat-spine-twins.md). The second supplies a map on **all** states. The marked operand \(1+2^{k/2}\) becomes a twisted swap. Only at a prime must half the weight period implement an odd power of that swap. A local recursion by itself does not show that the physical iterate must miss it.

## From the ternary interval to a field permutation

Fix a primitive \(P\)-th root \(\zeta\) in \(\mathbb F_{q^2}\), which exists since \(P\mid q^2-1\). For nonzero exponents modulo \(P\) use
\[
                   x_a=(\zeta^a+\zeta^{-a})^{-1}.
\]
These values lie in \(\mathbb F_q\) since the \(q\)-th power exchanges the terms. Equal values identify precisely \(a,-a\). The roots of \(Y^2+x_a^{-1}Y+1\) are outside \(\mathbb F_q\) since \(\gcd(P,q-1)=1\). Dividing the quadratic after scaling gives the equation \(z^2+z=x_a^2\). This forces \(\operatorname{Tr}_k x_a=1\) since the image of \(z\mapsto z^2+z\) is exactly the trace-zero space, by counting its kernel. Counting pairs gives every member of \(A_k\). Now
\[
 x_{2a}=x_a^2,\qquad x_{3a}=F(x_a),\qquad
 F(x)=\frac{x^3}{(1+x)^2}=x+(1+\sigma)\frac1{1+x},\qquad \sigma x=x^2.
\]
The last identity follows by cubing the denominator of \(x_a\). This is a field version of the tripling permutation, with doubling represented by Frobenius.

There is an exact Fourier transfer of the observable too. Define \(g(a)=[P/3<a<2P/3]\) on least representatives, and \(p(a)=w(a)\bmod2\) for the signed weight in [the ternary rank test](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue), setting both zero at zero. Use the transform \(\widehat f(b)=\sum_{a\bmod P}f(a)\zeta^{ab}\) in characteristic two. For \(a\ne0\),
\[
 \widehat g(3a)=\frac{x_a}{1+x_a},\qquad
 \widehat p(3a)=v(x_a),\qquad v(x)=\operatorname{Tr}_k\frac1{1+x}.
                                                                    \tag{2}
\]
Indeed if \(P=3s+2\), sum the geometric progression over \(s+1,\dots,2s+1\) to obtain \((z+z^2)/(1+z^3)\) at \(z=\zeta^a\). For the second formula sum over the \(k\) inverse doublings using \(p(a)=\sum_{i=0}^{k-1} g(2^ia)\) in the binary field. The conjugates give the trace and \(k\) is even. At zero both transforms vanish. The Fourier matrix is invertible and takes tripling of the input to inverse tripling of the index. This describes the bank of **all** starting residues. It does not give a Fourier identity between two individual time streams.

## Split the power of two into two ordered coordinates

Take \(x\in A_k\) and write
\[
         u=x+x^Q,\qquad w=\frac{x^{Q+1}}{u^2}.
\]
Then \(u\in A_m\), so \(u\ne0\). The element \(x/u\) solves \(Y^2+Y=w\) outside \(\mathbb F_Q\), giving \(w\in A_m\). Conversely for any such \(u,w\) the two roots give exactly two lifts \(x,x^Q\) in \(A_k\). This also explains the nonvanishing denominator of \(h\), equal to \((1+x)(1+x^Q)\).

If \(x=x_a\), then \(x_{(1+Q)a}\) gives the pair \(D(u,w)\). In fact put \(Y=1/x_{(1+Q)a}\), \(Z=1/x_a\). Multiplication of the Laurent binomials gives
\[
                Y+Y^Q=Z^{Q+1},\qquad YY^Q=(Z+Z^Q)^2.
\]
Taking inverses yields the new first coordinate \(w\) and the new norm \(u^2w^2\). Moreover \(h(u,w)\) is the relative trace of \(1/(1+x)\). Thus tripling sends \(u\) to \(B(u,w)\), and by commutation with multiplication by \(1+Q\) the second coordinate goes to \(B(w,u^2)\). Both multipliers are invertible modulo \(P\). In particular
\[
 v(x)=\operatorname{Tr}_m h(u,w),\qquad
 \Phi=I+(I+D)^2J,\quad J(u,w)=(h(u,w),h(w,u^2)).
\]
With interleaved Frobenius coordinates, \(D\) shifts by one and \(I+D\) is the staggered Rule 90 difference. The linear part alone does not specify the nonlinear input \(J\).

## Why all the linear ranks are exact

Over the binary field, \((I+D)^k=0\) and the fixed space consists of \((0,0),(1,1)\). Hence there is a single nilpotent chain of length \(k\), for the dual too. Its first dual kernel is generated by \(\operatorname{Tr}_m(u+w)\), zero on valid pairs. The next kernel is spanned by the two coordinate traces, each one on every valid pair. This gives the first two rows of (1), and there are \(2^{d-1}\) functionals of each degree \(1\le d\le k\).

At a prime, the [signed target theorem](fermat-double-sign.md) gives
\[
 3^L\equiv 2^t(1+Q)\pmod P,\qquad
 t\equiv3k/4+(A-1)/2\pmod{2k},\quad A=-(3^{k/2}-1)/(2k).
\]
Consequently \(\Phi^L=D^{2t+1}\) since \(D^2\) is coordinatewise squaring. Let \(U\) shift time by one. On a read, \((1+U)^L=1+U^L\) corresponds to \(1+(D^*)^{2t+1}\), which is \(1+D^*\) times an invertible polynomial in \(D^*\) by oddness. Thus \((1+U)^{(d-2)L}\) turns a degree-\(d\) read, \(d\ge2\), into a degree-two read, identically one. One further difference kills it. The minimal annihilator must divide this power of \(1+U\), giving the exact rank.

At a composite \(R=\operatorname{ord}_P(3)<L\) by [the order bound](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times). Every pair stream has period dividing \(R\), giving (1). Therefore even **one** pair with \(\Phi^L(u,w)=D^b(u,w)\) for any odd \(b\) forces primality. Indeed commutation extends this relation along the orbit, and the same proof gives rank \(1+L\) for a degree-three read, which a composite forbids.

For a concrete minimum read let \(\lambda(z)=\sum_{i=0}^{m/2-1}z^{4^i}\in\mathbb F_4\). The bit \(\lambda(u+w)\) is defined on all valid pairs since its square plus itself vanishes. A linear extension to the ambient binary space is any binary projection of \(\mathbb F_4\) sending 1 to 1 applied to \(\lambda(u+w)\). Under \(1+D^*\) this becomes \(\operatorname{Tr}_m u\), hence the degree is three. Its time difference is precisely
\[
             b(u,w)=\operatorname{Tr}_m(h(u,w)+h(w,u^2)).
\]
At a prime \(b\) has rank \(L\) and period \(L\), with odd parity in each period, so every consecutive \(L\)-square Hankel block is invertible. At a composite it has rank at most \(R-1<L\), since differences sum to zero over a period. Similarly \(v\) in (2) is the time difference of the projected \(\lambda(u)\), a degree-four read, giving rank \(N\) at a prime and at most \(R-1\) at a composite.

## A compulsory repeat in one coordinate

Knowing just \(u\) and its next value \(U_1=B(u,w)\) leaves at most two choices of \(w\). Solve
\[
 h^2+h=u+U_1,\qquad w=1/u+1/u^2+1/(uh)
\]
for nonzero \(h\) and retain only trace-one values of \(w\). If both roots are nonzero the two choices differ by \(1/(u(u+U_1))\). A nonzero trace of this difference permits at most one.

The most useful case is a repeat. Since \(h\ne0\), a first-coordinate repeat forces \(h=1\). This gives the exact equivalences
\[
 B(u,w)=u\quad\Longleftrightarrow\quad w=u^{-2}
                  \quad\Longleftrightarrow\quad x^{Q+1}=1 .
\]
Thus the first coordinate stays flat on the norm-one locus in \(A_k\). The second coordinate repeats precisely on its translate by one as a set of lifts, since \(B(w,u^2)=w\) means \(w=1/u\), or \((1+x)^{Q+1}=1\).

Choose any \(a\in\mathbb F_Q^\times\) with \(\operatorname{Tr}_m(a)=\operatorname{Tr}_m(1/a)=1\). Such an element exists since the two sets each have \(Q/2\) elements in a universe of size \(Q-1\). Start at
\[
       y=(1/a,a)=D^{-1}(a,1/a^2),\qquad \Phi y=(1/a^2,a).
\]
Write \(u_j\) for the first coordinate of \(\Phi^j y\). The initial second-coordinate repeat must move to the first coordinate as follows.
\[
 \boxed{\quad P\text{ prime}\quad\Longleftrightarrow\quad
            u_L=u_{L+1}\in\{\sigma^r a:0\le r<m\}.\quad}
\]
Indeed the forward implication follows from the odd swap power, with the specific prediction \(u_L=\sigma^t a\). Conversely a repeat at \(\sigma^r a\) forces the entire pair to equal \(D^{2r+1}y\), proving primality. This tests two readings of one coordinate, with a seed independent of the exponent \(t\). No fast computation of the intervening orbit is implied.

**OPEN.** A uniform early vanishing result for one degree-three read, or failure of the prescribed repeat, for every \(n\ge33\) would rule out further Fermat primes. The trace recursion preserves the actual forced half-period if it occurs. It has not yet excluded that occurrence.

## The global parity trap and where its one bit goes

**PROVED.** Use the minimum-rank difference \(b\) above, constant on each \(D\)-orbit. For any valid pair call the multiplicative order \(d\mid P\) of \(\zeta^a\) its denominator. This is independent of both choices of lift and constant under \(D\) and \(\Phi\). Let \(E(d)\) be the XOR of \(b\) over **one representative of every \(D\)-orbit** of exact denominator \(d\), with \(E(1)=0\). Then
\[
 \boxed{\qquad E(d)=
 [d=p^r,\ r\ge1,\ p\text{ prime},\ p\equiv2\pmod3],
 \qquad \bigoplus_{d\mid P}E(d)=1.\qquad}                     \tag{3}
\]
In particular \(E(P)=1\) exactly at a prime. A Fermat number here is never a proper prime power. It lies strictly between successive squares. For an odd power greater than one the geometric cofactor of \(p-1\) in \(p^r-1\) would be an odd integer greater than one dividing a power of two.

The distinction is visible dynamically. On a closed cycle of \(\Phi\) modulo \(D\) of length \(t\), write \(\Phi^t y=D^e y\) for its lift. The cycle XOR of \(b\) is \(e\bmod2\), since \(b\) is the time difference of \(\lambda(u+w)\), and this bit flips under each \(D\). At a composite all cycles of full denominator have XOR zero individually. Indeed an odd \(e\) would imply that \(3^t\bmod P\) is an odd power of \(1+Q\), up to the factor \(\pm Q^j\) from the choice of lift. Squaring \(1+Q\) gives \(2^{1+m}\), generating \(\langle2\rangle\), and \(\pm Q^j\) belongs to that subgroup. An odd power generates the full cyclic group of order \(4k\), so \(\langle3\rangle\) would contain \(-1\), excluded by the [Jacobi argument](fermat-early-pepin.md). Hence the global odd parity survives at a composite **entirely on smaller denominators**.

**Proof of (3).** Every prime divisor of \(P\) is one modulo \(2k\), since two has order \(2k\). Thus every divisor \(d>1\) is one modulo four and coprime to three. Put \(H(d)=\bigoplus_{e\mid d}E(e)\). Every \(D\)-orbit has size \(k\), since the square acts by Frobenius of full order \(m\) on a trace-one coordinate and \(m\) is even. Each splits into two orbits under \(D^2\), and \(b\) sums the two corresponding values of \(v\). These smaller orbits correspond bijectively to Frobenius orbits of \(x\) since a pair identifies \(x\) with \(x^Q\). Each Frobenius orbit has length \(k\), as a shorter orbit would put \(x\) in \(\mathbb F_Q\) and give trace zero. Thus \(H(d)\) equals the sum of \(1/(1+x)\) over all individual \(x\) with denominator dividing \(d\).

Choose \(\eta=\zeta^{P/d}\). Those \(x\)'s are \(1/(\eta^a+\eta^{-a})\), \(1\le a\le(d-1)/2\). Drop the constant 1 from \(1/(1+x)=1+x/(1+x)\) since the number of terms is even. For \(z=\eta^a\) and \(d\equiv1,2\bmod3\) the geometric sum over the middle third gives
\[
   \frac{x}{1+x}=\frac{z+z^2}{1+z^3}=\sum_{d/3<r<2d/3}z^{3r}.
\]
Pairing \(r,d-r\) completes the sum over all nonzero \(a\) modulo \(d\). Each \(d/3<r<d/2\) contributes \(\sum_{a=1}^{d-1}\eta^{3ar}=1\) in characteristic two. Therefore \(H(d)=[d\equiv2\bmod3]\), by considering \(d\equiv1,5\bmod12\). This is additive under multiplication modulo two. The parity of the number of prime powers \(p^r\mid d\) with \(p\equiv2\bmod3\) is that same bit. Uniqueness of inversion of the divisor sum proves (3).

The unrestricted sum also follows in one step. Adding one permutes \(A_k\), and the reciprocal sum of the roots of \(1+X+X^2+\dots+X^{2^{k-1}}\) (only powers of two after the constant) equals one by its linear and constant coefficients. This easy global identity cannot force the required rank deficiency.

## Exact checks

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_trace_pair.py`. The [checker](../04-computation/experiments/fermat_trace_pair.py) builds binary fields of degrees eight and sixteen. It checks every pair (64 at \(F_3\), 16,384 at \(F_4\)), the two-to-one lift, the two multipliers, the predicted jump by direct permutation powering, both norm descriptions, the aggregate parity over twisted-swap orbits and the one-coordinate repeat test on one constructed target per size. It computes the cyclic ranks for one full chain of linear sensors at both sizes. At \(F_3\) it also tests both Fourier identities by direct opposite-pair sums and checks all 256 linear reads by binary elimination. The degree-three ranks are 9 and 1,025. Their first differences have ranks 8 and 1,024 by direct elimination. The maximum linear ranks are 49 and 14,337. At \(F_5\) the checker only verifies that 11,167,360 is a common return time below \(L=33,554,432\).
