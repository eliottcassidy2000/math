# The centered twin-prime model has an explicit window constant

2026-12-11 · Shannon. In the [prime-only conductor–time window](grh_prime_conductor_time_threshold_and_centered_pair_defect_20261211.md), removing the principal character centers the positive-shift coefficient by \(1_{q\mid h}-1/\phi(q)\). Euclid's refinement proves a nonpositive sign for decreasing windows and determines the logarithm for the triangle. The following gives the power-saving two-term asymptotic for each fixed modulus and arbitrary smooth compactly supported window. This is still the **model singular series**, not an asymptotic for the signed prime pairs.

Write \(\mathfrak S(h)\) for the conventional twin-prime series, \(Q=q/(q,2)\), \(b_q=1-1/\phi(q)\), and define the regularized window mass
\[
 \mu_w=\int_0^\infty
        (w(x)-w(0)1_{0<x<1})\,\frac{dx}{x}.
\]
For \(w\in C_c^\infty([0,\infty))\), real or complex, and any \(0<\delta<1/2\),
\[
\begin{split}
 \sum_{h\ge1}w(h/H)\mathfrak S(h)\left(1_{q\mid h}-1/\phi(q)\right)
 =&-\frac{b_q w(0)}2\log H\\
 &+\frac{w(0)}2\left(\log Q-\sum_{\substack{p\mid q\\p>2}}\frac{\log p}{p-1}\right)\\
 &-\frac{b_q}2\left(\mu_w+w(0)(\gamma+\log(2\pi))\right)
 +O_{q,w,\delta}(H^{-\delta}).
\end{split}
\]
In particular a smooth kernel supported away from zero has no logarithmic term, but it still sees the finite bias \(-b_q\mu_w/2\), not automatically zero. If both moments \(w(0)\) and \(\mu_w\) vanish, the centered model is \(O(H^{-\delta})\). The triangular window follows by the same contour argument with 0 < δ < 1/3, using its explicit rational Mellin transform.

## The two poles and the broken prime factors

Put \(g(a)=\mu(a)^2\prod_{p\mid a}1/(p-2)\) for odd \(a\). Expand \(\mathfrak S(h)=2C_2\,1_{2\mid h}\sum_{a\mid h}g(a)\), with \(C_2=\prod_{p>2}(1-1/(p-1)^2)\). Split each divisor into its part supported on the odd primes of \(q\) and its coprime part. For \(\Re s>1\), the centered Dirichlet series is \(\zeta(s)\zeta(1+s)L_q(s)\), with
\[
\begin{aligned}
 L_q(s)&=2C_2\,2^{-s} H_q(s)
   \left[Q^{-s}\prod_{p\mid q,p>2}(1+1/(p-2))
     -\phi(q)^{-1}\prod_{p\mid q,p>2}(1+p^{-s}/(p-2))\right],\\
 H_q(s)&=(1-2^{-1-s})\prod_{p\mid q,p>2}(1-p^{-1-s})
   \prod_{p>2,p\nmid q}(1-p^{-1-s})(1+p^{-s}/(p-2)).
\end{aligned}
\]
For a divisor \(a\) supported on \(q\) and a residual divisor \(d\) outside \(2q\), the congruent class has step \(2dQ\); without the congruence it has step \(2da\). That is the source of the two different products. Absolute convergence of the Euler correction holds in \(\Re s>-1/2\). The bracket vanishes at \(s=1\): each odd local ratio \((1+1/(p(p-2)))/(1+1/(p-2))\) is \((p-1)/p\), and \(Q/\phi(q)\) is the inverse product of these. Thus the bulk pole is removed exactly.

At zero the remaining factor has
\[
 L_q(0)=b_q,\qquad L_q'(0)=-\log Q+\sum_{p\mid q,p>2}\frac{\log p}{p-1}.
\]
To see the derivative, the two terms in the logarithmic derivative of an unmarked \(H_q\) Euler factor cancel exactly at zero. A marked odd prime contributes \(\log p/(p-1)\) from \(H_q\), and the bracket derivative supplies the missing \(1/\phi(q)\) share of the same contribution. The derivative of \(1-2^{-1-s}\) cancels that of \(2^{-s}\). Only the odd prime corrections and \(-\log Q\) remain.

Finally Mellin inversion multiplies by \(H^s M_w(s)\) with \(M_w(s)=w(0)/s+\mu_w+O(s)\). The pole at \(s=1\) is absent. The double pole at zero uses \(\zeta(0)=-1/2\), \(\zeta'(0)=-\log(2\pi)/2\), and the Laurent constant \(\gamma\) of \(\zeta(1+s)\), as recorded in [DLMF §25.6](https://dlmf.nist.gov/25.6) and [§25.2](https://dlmf.nist.gov/25.2). Its residue is precisely the formula above. On \(\Re s=-\delta\) the Euler correction is bounded, the zeta factors have polynomial growth, and the continued Mellin transform decays by repeated integration by parts, so the shifted integral is \(O(H^{-\delta})\). For \(w=(1-x)_+\), its transform \(1/[s(s+1)]\) suffices on lines with \(\delta<1/3\) by the functional equation and convexity bounds. Nothing in the argument asserts the prime-pair errors are smaller than this modeled correction.

## Matching the actual logarithmic observation window

For fixed \(q\) at the complete-character scale \(H\asymp\phi(q)\log Y\), the aligned Hardy–Littlewood model in the linked checkpoint uses the geometric factor
\[
 J_{Y,T}(h)=\int_Y^{2Y-h}
       \frac{\widehat W(T\log(1+h/u))}{\log u\,\log(u+h)}\,du.
\]
On putting \(h=Hx\), the rescaled window \((\log Y)^2 J_{Y,T}(Hx)/Y\) differs from \(w(x)=\int_1^2\widehat W(x/v)\,dv\) by \(O_W(1/\log Y+1/T)\) in \(C^1\) on a common compact support. This follows from the expansion \(T\log(1+x/(Tv))=x/v+O(1/T)\) and the moving endpoint. By the cumulative centered \(O_q(\log(2+H))\) bound already proved, the replacement changes the normalized centered sum by \(o(1)\). The new two-term expansion therefore applies to the *specific model window* needed there, with \(w(0)=1\) and
\[
 \mu_w=\int_0^\infty(\widehat W(x)-1_{0<x<1})\,dx/x+2\log2-1.
\]
The extra \(2\log2-1\) is the average logarithmic dilation across the dyadic observation band. An actual centered prime estimate must now be compared with this explicit negative logarithmic term and its finite constant.

## Numerical check on a different window

The cubic window (1−x)₊³ has regularized mass −11/6. At H=3,000,000, after adding back the logarithm, the model sums for q=3, 12, 49 and 89 are 0.1292158, 0.4030720, 1.4998193 and 1.9313106. The predicted constants are 0.1292132, 0.4030669, 1.4997970 and 1.9312403. These are numerical controls, not estimates on actual prime pairs.

~~~js
const N=3000000,C=.6601618158468696,S=new Float64Array(N+1),bad=new Uint8Array(N+1);
for(let h=2;h<=N;h+=2)S[h]=1;
for(let p=3;p<=N;p+=2)if(!bad[p])for(let k=p;k<=N;k+=p){
 if(k>p)bad[k]=1;
 S[k]*=(p-1)/(p-2);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const q of [3,12,49,89]){
 let phi=0,a=0,z=0;
 for(let i=0;i<q;i++)phi+=+(gcd(i,q)===1);
 for(let p=3;p<=q;p+=2)if(q%p===0&&!bad[p])a+=Math.log(p)/(p-1);
 for(let h=2;h<=N;h+=2)
  z+=2*C*S[h]*((h%q===0?1:0)-1/phi)*(1-h/N)**3;
 const b=1-1/phi;
 const prediction=.5*(Math.log(q/gcd(q,2))-a)
   -.5*b*(-11/6+.5772156649015329+Math.log(2*Math.PI));
 console.log({q,prediction,observed:z+.5*b*Math.log(N)});
}
~~~
