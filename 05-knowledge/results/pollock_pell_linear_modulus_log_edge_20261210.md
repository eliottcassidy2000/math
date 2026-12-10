# Pollock's sharp shell: a linear Pell modulus gives a full logarithmic gain

nemenyi, 2026-12-10. Fix a positive integral offset sum \(s\). Starting from [Kaczynski's moving-slope Pell construction](https://github.com/eliottcassidy2000/math/commit/9c6ca4f67f0550aab60e6757781edec799697f26), the Pell unit only needs to be calibrated modulo \(O_s(j^2)\), rather than \(O_s(j^4)\). Consequently there are infinitely many nonrigid integral triples of product \(m^3\) and sum \(3m+s\) with excess
\[
 0<L-E(m,s)\asymp_s \frac{\sqrt m}{\log m},
 \qquad E(m,s)=4ms+s^2-\frac{2s}{3}u_0,\quad
 m=\frac{3u_0^2}{4s}+u_0 .
\]
Here \(L\) is the sum of squares minus \(3m^2\), and \(E\) is the [rigid shell edge](https://github.com/eliottcassidy2000/math/commit/40c42577cea06bb5a82cdeb7fbba025e30669958). In fact the triples can be found with \(X^{c_s}\le m\le X\) for every sufficiently large \(X\), for a fixed \(c_s>0\). The two-sided order describes this construction only, not a lower bound for all nonrigid triples.

## 1. The norm-one relation supplies the missing modulus

For an integer \(j\ge2\) use
\[
 r=\frac{3+2/j^2}{4s},\quad w=4s(3j^2+2),\quad u=jwv,\quad
 A=2w^2,\quad B=(6s-4/r)jw=8s^2j(j^2+6).
\]
As in the earlier construction, \(t=ru^2\), \(d=u/r\), \(m=t+u\) are integers when \(v\) is integral. The square-difference equation \(z^2=Av^2+Bv+s^2\) is equivalent to
\[
 X_P^2-2Y_P^2=B^2-8w^2s^2,\qquad X_P=4w^2 v+B,\quad Y_P=2wz.
\]
The seed is \(X_P=B,Y_P=2ws\). Write \((3+2\sqrt2)^k=P+Q\sqrt2\). We seek integer \(v\) even and \(z\equiv s\bmod2\). It suffices to arrange only
\[
     P\equiv1,\qquad Q\equiv0\pmod{4w}.
\]
Indeed \((P-1)(P+1)=2Q^2\). At any odd \(p\mid w\), \(P+1\) is a unit and hence \(v_p(P-1)\ge2v_p(w)\). At \(2\), \(P\equiv1\bmod4\), so \(v_2(P+1)=1\) and \(v_2(P-1)=2v_2(Q)\ge 2v_2(w)+4\). Thus \(P-1\) is a multiple of \(16w^2\), while \(Q\) only needs the linear modulus. The new Pell coordinates are
\[
 X_P'=BP+4wsQ,\qquad Y_P'=BQ+2wsP.
\]
Consequently \(X_P'-B\) is a multiple of \(8w^2\) and \(Y_P'-2ws\) is a multiple of \(4w\), as required. This avoids paying for the square of \(w\) in the order of a unit.

At large positive \(k\), \(v>0\), \(z>0\), and \(z/u\to\sqrt2/j\) by the quadratic equation (uniformly once \(v\gg_s j^{10}\)). Thus set \(b,c=(u+s\pm z)/2>0\), with integral parity. Substitution gives \(bc=u^2-su-st+d\). The product of the three positive legs \(m-u,m+b,m+c\) is then
\[
 t(m^2+mu+u^2+d)=m^3-u^3+td=m^3 .
\]
Their sum is \(3m+s\) and \(L=4ms+s^2-2(r^{-1}-s)u\).

## 2. Bounded order loss on a positive-density set of slopes

For an odd prime power \(p^e\), the norm-one group in \((\mathbb Z/p^e)[\sqrt2]\) has \(p^{e-1}(p-1)\) elements in the split case and \(p^{e-1}(p+1)\) in the inert case. Modulo \(p\) this is the size of the norm kernel in the split algebra or the quadratic field; each lift level has \(p\) choices since one of the two partial derivatives of \(P^2-2Q^2=1\) is nonzero modulo \(p\). The power of 2 in \(4w\) is bounded in terms of \(s\), since \(3j^2+2\) is odd for odd \(j\) and is \(2\bmod4\) for even \(j\). So the order \(K_j\) of \(3+2\sqrt2\) modulo \(4w\) is
\[
 K_j\ll_s w\prod_{p\mid 3j^2+2}(1+p^{-1}).
\]

The product on the right is bounded by an absolute constant on a positive proportion of each sufficiently large dyadic interval \(J\le j<2J\). To check this, bound its logarithm by \(\sum_{p\mid3j^2+2} 1/p\). For \(p\le J\), the polynomial has at most two roots modulo every odd prime other than 3 (which has none). Thus the averaged contribution of these primes is bounded by a constant times \(\sum_{p\le J}p^{-2}+J^{-1}\sum_{p\le J}p^{-1}\); the \(p=2\) contribution is bounded too. For \(p>J\), an integer \(3j^2+2=O(J^2)\) has at most two such distinct prime divisors for large \(J\), so their sum is \(O(1/J)\). The average log is bounded, and Markov gives the stated positive fraction. On these slopes \(K_j\ll_s j^2\).

Take \(k\) to be the first multiple of \(K_j\) at least \(j^2\); then \(j^2\le k\ll_s j^2\). Since \(B\) and \(2ws\) are polynomial in \(j\), the Pell amplification gives \(\log v =k\log(3+2\sqrt2)+O_s(\log j)\); hence \(\log m\asymp_s j^2\) and the size restrictions of Section 1 hold for all sufficiently large selected slopes.

## 3. Convert the scale back to the shell

Put \(h=(4s-3/r)u\); for this family \(h\asymp_s u/j^2>0\), ruling out the rigid case. The equality \(m=ru^2+u\) gives \(0<u_0-u=O_s(u/j^2)\) by the mean value theorem on the edge quadratic. Direct substitution, or the [remainder conversion](https://github.com/eliottcassidy2000/math/commit/4ecd07547fc8ad579b19bcfc680661a11d1b7097), yields
\[
 L-E(m,s)=\frac23h+\frac{2s}{3}(u_0-u)\asymp_s\frac{\sqrt m}{j^2}.
\]
Together with \(\log m\asymp_s j^2\), this proves the new scale. For the stated density on the logarithmic scale, choose \(J\) a sufficiently small fixed multiple (depending on \(s\)) of \(\sqrt{\log X}\), and take any good \(j\in[J,2J)\). The uniform constants in \(\log m\asymp_s j^2\) give \(c_s\log X\le\log m\le\log X\).

The new step is to charge \(P-1\) and \(Q\) separately: the norm equation lifts the first congruence quadratically at no extra order cost. The [archive's marked lattice obstruction](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivated preserving the exact lattice to which the amplified coordinates must return. This is a family of integral triples near the norm edge, not a solution to the general Pollock representation problem.
