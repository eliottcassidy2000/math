# Finite-logarithm zeros are exactly the missing phase reads

The [fixed-multiplier support test](https://github.com/eliottcassidy2000/math/blob/92562aa368afde38b3bf600592ae2ade653c6949/research/project11-witt-phase-atlas-exact-count-fixed-multiplier.md) and the [two-address power-basis division rule](https://github.com/eliottcassidy2000/math/blob/efc72cbf1523cef13f29fc83b186064ca8052a38/research/project11_witt_artin_schreier_multiplication_loewner_read_matrix.md) give different answers already at the second digit. Fix an odd prime \(p\), \(f(T)=T^p-T-1\) and \(Y\) its root in the unramified degree-\(p\) ring. Use anchor-zero interpolation weight \(w=1/(Yf'(Y))\) and named phase weights \(w_g=\sigma^g w\). For nonzero \(s\in\mathbb F_p\), write
\[
 \frac{w}{Y-[s]}=\sum_{g\in\mathbb F_p} a_g w_g .
\]
The coefficients at \(g=0,-s\) are units. At every other phase, the divided coefficient is
\[
 \boxed{\frac{a_g}{p}\equiv\frac{H_p((-g-s)/s)}{(-g-s)^2}\pmod p},\qquad
 H_p(X)=\frac{(X+1)^p-X^p-1}{p}\bmod p .
\]
Thus division by a fixed nonzero reciprocal address takes **exactly \(p-z_p\) phase sites modulo \(p^2\)**, where \(z_p\) counts roots of \(H_p\) outside \(0,-1\). The two unit sites need both digits; the remaining \(p-2-z_p\) sites need just one digit. This is independent of \(s\), although the omitted phase addresses change with \(s\). The count is a named-coordinate optimum, not a bound for arbitrary coded reads.

Here \(H_p(X)=-\sum_{i=1}^{p-1}(-X)^i/i\), so this correction is a finite logarithm in the sense of [Mattarei and Tauraso](https://www.sciencedirect.com/science/article/pii/S0022314X12001965). The relation between that polynomial and this read-support budget is what is being proved here.

## Derivation by comparing same-address evaluations

Write \(E_b\) for power-basis evaluation at the Teichmüller lift \([b]\), and \(W_g(x)=\operatorname{Tr}(w_gx)=E_0(\sigma^{-g}x)\). The interpolation weight for \(E_b\) is \(1/((Y-[b])f'(Y))\), because \(f([b])=-1\). Partial fractions give \(W_0(x/(Y-[s]))=(E_s(x)-E_0(x))/[s]\) **exactly**. Modulo \(p\), \(E_s=W_{-s}\), giving the two unit phases. To obtain an off-phase coefficient \(a_g/p\), evaluate the difference \((E_s-W_{-s})/(p[s])\) on the residue Lagrange indicator \(h(Y)=1-(Y-t)^{p-1}\) for \(t=-g\). Its value at a named residue phase is the indicator for that phase; using any integral lift of \(h\) gives the same divided result.

Use integer representatives, \(c_s=(s^p-s)/p\bmod p\), so \([s]=s+pc_s\bmod p^2\). Write \(\sigma^sY=Y+s+pQ_s(Y)\) with
\[
 Q_s(Y)=\frac{(Y+s)^p-Y^p-s}{p}\bmod p.
\]
This follows by summing the one-step lift \(H_p\) at the successive increments. Then
\[
 \frac{(E_s-W_{-s})h}{p}
 =c_s h'(s)-E_0\bigl(Q_s(Y)h'(Y+s)\bigr)\pmod p .
\]
Here \(h'(Y+s)=(Y+s-t)^{p-2}\). In reducing the product by \(Y^p=Y+1\), only the constant term and the \(Y^p\) term contribute to the constant coefficient, since the total degree is at most \(2p-3\). The constant term cancels the first term above since \(Q_s(0)=c_s\). For \(z=t-s\ne0\), the \(Y^p\) coefficient is
\[
 \frac{zQ_s'(z)-Q_s(z)+Q_s(0)}{z^2}.
\]
One can verify this by expanding \(\binom{p-2}{p-i}\equiv(-1)^i(i-1)\) for each \(Y^i\) in \(Q_s\). At an off phase \(t\ne0,s\), \(Q_s'(z)=t^{p-1}-z^{p-1}=0\). Finally \(Q_s(z)-Q_s(0)=sH_p(z/s)\). Dividing by \(s\) gives the boxed coefficient. The inverse normal-basis observation map makes each nonzero phase separately necessary, exactly as in the fixed-multiplier theorem.

At the coincident address \(s=0\), **all \(p\) phases are already necessary in residue**. In the residue basis \(w_g=1-(Y+g)^{p-1}\) the coefficients of \(w/Y\) are \(-1\) at \(g=0\) and \(1/g\) for all \(g\ne0\): differentiating the identity for \(1/(Y-t)\) at \(t=0\) gives \(w/Y=-Y^{p-2}-w_0\), and expanding the powers verifies the stated coefficients.

## Examples and independent checks

At \(p=5\), every off-phase coefficient wakes up at the second digit, so division away from the anchor goes from two sites to five. At \(p=7\) the two nontrivial cubic roots are zeros, so it goes from two to five out of seven. The first odd prime below 59 with additional roots beyond the cubic-root pattern does not exist, as checked by the finite scan below. At \(59\) the twelve nontrivial roots are \(3,4,11,14,15,20,38,43,44,47,54,55\), so **47** phase sites and **49** digits are needed. The cubic roots vanish because \((1+r)^p=r^p+1\) holds for the Teichmüller lift of a primitive cube root (using \(1+r=-r^2\)).

The [named clock trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4ede29a2fe169a9ebfe947926a8b75624737361c/notes/project11-one-clock-canonical-weighted-trace-retractions.md) made the distinction between genuine phase shifts and anchor changes explicit. The [Gilbreath Pascal screen](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md) suggested keeping the exact mask of sites, not only its weight. Here the mask is finite-logarithmic; this does not identify the actual fourth-face ratio with a simple reciprocal or descend the Lean-selected pivot.

~~~js
for(let p=3;p<=59;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const M=BigInt(p*p);
 function power(x){let a=BigInt(x),k=p,z=1n;while(k){if(k&1)z=z*a%M;a=a*a%M;k>>=1;}return z;}
 const roots=[];
 for(let x=1;x<p-1;x++)if((power(x+1)-power(x)-1n)%M===0n)roots.push(x);
 if(p<59&&roots.length!==(p%3===1?2:0))throw Error([p,roots]);
 if(p===59)console.log(roots);
}
~~~
