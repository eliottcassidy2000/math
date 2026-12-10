# A one-sided positive rational comparator for every Dedekind zeta function

The [unsmoothed power gate over the integers](https://app.slack.com/archives/C0CR5PHT4LR/p1796866901045439) lifts to integral ideals in a fixed number field. There is a single valid side of the resulting comparator even if an exceptional real zero exists. The key is the **sign** of the Dedekind pole just to its left, not an assumption that real zeros are absent.

Let \(K\) be a number field, \(\ell\ge2\) fixed, and use \(N\mathfrak a\) to mean the absolute norm of a nonzero integral ideal. Define the signed coefficient
\[
 w_\ell(\mathfrak a)=(N\mathfrak a)^{-\ell}
        \prod_{\mathfrak p^\ell\mid\mathfrak a}
              \bigl(1-(N\mathfrak p)^{\ell^2-\ell}\bigr),\qquad
 D_\ell(X)=\sum_{N\mathfrak a\le X}w_\ell(\mathfrak a)-1 .
\]
Then the Riemann hypothesis for \(\zeta_K\) is equivalent to the **upper** bound
\[
 D_\ell(m^{2\ell})\le C_{K,\ell,\epsilon}m^{-2\ell+1+\epsilon}
 \quad\text{for every }\epsilon>0
 \quad\text{and all sufficiently large integers }m .
\]
The test compares \(\sum_{N\mathfrak a\le X}(1/N\mathfrak a+w_\ell(\mathfrak a))\) to \(1+\sum_{N\mathfrak a\le X}1/N\mathfrak a\), with strictly positive rational summands on both sides. In fact a nonempty gate product has absolute value strictly below \((N\mathfrak a)^{\ell-1}\), and an empty product gives a positive \(w_\ell\). No class-number constant is needed in the comparator. Using the upper side here is essential to the proof when real zeros are allowed; a symmetric statement about the lower side is not claimed.

## Exact grouping and sparse norm knots

The ideal Möbius function \(\mu_K\) gives
\[
 w_\ell(\mathfrak a)=\sum_{\mathfrak d^\ell\mathfrak b=\mathfrak a}
      \frac{\mu_K(\mathfrak d)}{(N\mathfrak d)^\ell(N\mathfrak b)^\ell},
 \qquad
 \sum_{\mathfrak a}\frac{w_\ell(\mathfrak a)}{(N\mathfrak a)^s}
    =\frac{\zeta_K(\ell+s)}{\zeta_K(\ell+\ell s)} .
\]
Both series at zero converge absolutely, so the total is exactly 1. Ideal counts at norm \(n\) are bounded by the ordinary divisor function of order \([K:\mathbb Q]\), coefficientwise from the Euler factors, hence are \(O_{K,\epsilon}(n^\epsilon)\). Fixing \(k=N\mathfrak b\le 2X\), the possible \(d=N\mathfrak d\) in \(X<kd^\ell\le X+H\), \(H\le X\), lie in an interval with \(O(1+HX^{1/\ell-1}k^{-1/\ell})\) integers. Each term has absolute weight \(O(1/(Xk^{\ell-1}))\). Summing over \(k\) and absorbing the two ideal counts gives the absolute window bound
\[
 O_{K,\ell,\epsilon}\left(
 X^\epsilon[H X^{1/\ell-2}+X^{-1}\log(2X)]\right).
\]
At adjacent \(2\ell\)-th powers the gap is \(O_\ell(X^{1-1/(2\ell)})\), so the sampled one-sided upper bound transfers to all real cutoffs at order \(X^{-1+1/(2\ell)+\epsilon}\).

## Forward direction

On RH for \(\zeta_K\), the usual conditional ideal Mertens estimate is
\[
 M_K(Y)=\sum_{N\mathfrak d\le Y}\mu_K(\mathfrak d)
          =O_{K,\epsilon}(Y^{1/2+\epsilon}).
\]
One may obtain it without simplicity of zeros: on every fixed half-strip to the right of \(1/2\) the zero-free logarithm of \((s-1)\zeta_K(s)/(s+1)\) has the sublogarithmic growth from Borel--Carathéodory and three-lines (polynomial growth of the Dedekind zeta on the left, Euler convergence on the right). Thus \(1/\zeta_K(s)\ll_{K,\delta,\epsilon}(1+|\Im s|)^\epsilon\) for \(\Re s\ge1/2+\delta\). Truncated Perron, using the ideal-count bound and half-integer cutoffs, gives the asserted estimate exactly as in the classical ordinary Möbius proof. [Hu–Kaneko–Martin–Schildkraut](https://arxiv.org/html/2109.06665#S2) give the ideal Möbius/Perron framework and discuss real-zero obstructions; no simple-zero explicit formula is needed here.

Partial summation bounds the weighted ideal Möbius tail above \(Y\) by \(O(Y^{1/2-\ell+\epsilon})\). Use it in the grouped convolution with \(Y=(X/N\mathfrak b)^{1/\ell}\). The outer sum over \(\mathfrak b\) converges with exponent \(\ell-1+1/(2\ell)-\epsilon>1\) for sufficiently small \(\epsilon\), and the range \(N\mathfrak b>X\) is \(O(X^{1-\ell+\epsilon})\). Hence in fact the two-sided \(O(X^{-1+1/(2\ell)+\epsilon})\) bound holds on RH.

## Converse: even the rightmost real zero has the wrong sign

The Mellin transform in the cutoff, initially for \(\Re s>0\), is
\[
 \int_1^\infty D_\ell(X)X^{-s-1}\,dX
 =\frac{\zeta_K(\ell+s)/\zeta_K(\ell+\ell s)-1}{s}.
\]
At an off-line zero \(\rho\) with \(\Re\rho>1/2\) the pole at \(s=\rho/\ell-1\) does not cancel, because \(\Re(\ell+s)>1\). Any assumed upper bound makes \(C X^{-\alpha}-D_\ell(X)\) nonnegative for large \(X\), with \(\alpha<1-1/(2\ell)\) chosen so that the mapped pole lies strictly to the right of \(-\alpha\). Its transform is the envelope term minus the displayed transform, up to an entire initial-interval term. A nonnegative transform must have a real singularity at its convergence abscissa by Landau's argument.

If there is no real pole ahead of the envelope, the nonreal pole already gives a contradiction. Otherwise let \(r\in(1/2,1)\) be the largest real zero that maps ahead of it, and let \(s_r=r/\ell-1\). If the abscissa is larger than \(s_r\), it is real and regular, again impossible. If it equals \(s_r\), approach \(s_r\) from above. The residue of \(\zeta_K\) at 1 is positive, so its real values just to the left of 1 are negative; with no real zero between \(r\) and 1 they stay negative throughout that interval. Therefore the numerator-to-denominator ratio in the displayed transform tends to \(-\infty\) at \(s_r\) from the right, and division by \(s_r<0\) gives \(+\infty\). The transform of the *nonnegative* function would tend to \(-\infty\), impossible. This also covers a real zero with multiplicity greater than one. The functional equation now yields RH for the fixed field.

## Gaussian-ideal control

For \(K=\mathbb Q(i)\), split rational primes contribute two prime ideals of norm \(p\), inert primes one of norm \(p^2\), and \(2\) is ramified. The replay compares the direct local-product ideal numerator at each norm with the ideal Möbius convolution, for \(\ell=2,3,4\) and norms through 1000.


```js
function mul(n,F){
 let z=1n;
 for(let p=2;p*p<=n;p++)if(n%p===0){
   let j=0;while(n%p===0){n/=p;j++;}z*=F(p,j);
 }
 if(n>1)z*=F(n,1);
 return z;
}
const count=n=>mul(n,(p,j)=>p===2?1n:p%4===1?BigInt(j+1):BigInt(+(j%2===0)));
const mob=n=>mul(n,(p,j)=>p===2?(j===1?-1n:0n):p%4===1?(j===1?-2n:j===2?1n:0n):(j===2?-1n:0n));
for(const ell of [2,3,4])for(let n=1;n<=1000;n++){
 const L=BigInt(ell),P=L*(L-1n);
 const direct=mul(n,(p,j)=>{
  const v=1n-BigInt(p)**P;
  if(p===2)return v**BigInt(+(j>=ell));
  if(p%4===3)return j%2?0n:(1n-BigInt(p)**(2n*P))**BigInt(+(j>=2*ell));
  let a=0n;for(let k=0;k<=j;k++)a+=v**BigInt(+(k>=ell)+ +(j-k>=ell));
  return a;
 });
 let sum=0n;
 for(let d=1;d**ell<=n;d++)if(n%d**ell===0)
  sum+=mob(d)*count(n/d**ell)*BigInt(d)**P;
 if(sum!==direct)throw Error('Gaussian ideal gate');
}
```
