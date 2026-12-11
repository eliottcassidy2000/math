# Consecutive anti-phase Fejér heights uniquely maximize the maximal-order cutoff

Fix \(m+1\) distinct microscopic height offsets \(\alpha_0<\cdots<\alpha_m\), and take signed Fejér deficits at physical heights \(t+\alpha_j/T\), where \(T=\log X\). A positive-weight convex mean can cancel its endpoint-prime phase to order \(m\) **if and only if each successive gap is an odd multiple of \(\pi\)**. This is the largest possible order with \(m+1\) distinct fixed offsets. Among all such maximal-order banks, consecutive \(\pi\)-spacing uniquely makes the joint exceedance hardest, up to translating the whole bank: its critical constant \(A_*\) on the \(u^2(\log u)^{4+2m}\) scale is largest. The statement concerns the [actual signed Fejér test](grh_fejer_explicit_formula_signed_joint_tail_20261211.md), not optimization over kernels or over rates on arbitrary bank families.

## Positive weights and the Vandermonde obstruction

Let \(s=\log(p/X)/T\), so the mean phase overlay is \(V(s)=\sum_j w_j e^{-i\alpha_j} e^{-i\alpha_js}\), where \(w_j\ge0,\sum w_j=1\). A zero of order at least \(m\) at \(s=0\) means
\[
        \sum_j v_j\alpha_j^\ell=0\quad(0\le\ell<m),
        \qquad v_j=w_je^{-i\alpha_j}.
\]
With \(\Delta_j=\prod_{k\ne j}(\alpha_j-\alpha_k)\), the only solutions of the linear equations are \(v_j=z/\Delta_j\) for some complex scalar \(z\). This follows from the leading coefficients in Lagrange interpolation, or directly from the Vandermonde rank. In particular all weights must be nonzero, and their phases, after one common phase, have alternating signs. Since the signs of \(\Delta_j\) alternate with \(j\), this is exactly the odd-gap condition. The weights are unique, \(w_j=|\Delta_j|^{-1}/\sum_k|\Delta_k|^{-1}\). The next moment is nonzero by the same interpolation identity for \(x^m\); order \(m+1\) is impossible.

The magnitude of the leading coefficient in \(V(s)\) is
\[
   D(\alpha)=\left(m!\sum_j|\Delta_j|^{-1}\right)^{-1}.
\]
If every gap is an odd multiple of \(\pi\), then
\[
 |\Delta_j|\ge \pi^m j!(m-j)!,\qquad D(\alpha)\ge(\pi/2)^m,
\]
and the inequality is strict if even one gap is larger than \(\pi\) (take an endpoint's product already). Consecutive gaps give equality and recover the binomial weights.

This also tests asymptotic mean cancellation, rather than only an exact fixed-weight algebraic identity. If a sequence of convex means has overlay \(O(T^{-m})\) on any fixed nontrivial interior prime-fraction interval, expand in powers of \(\log(p/X)\). On that interval the scaled Taylor polynomial of degree \(m\) is \(O(1)\), with a uniformly \(O(1/T)\) remainder after multiplying by \(T^m\). Coefficient norm equivalence forces each moment of order \(\ell<m\) to be \(O(T^{-(m-\ell)})\). Any subsequential limit of the simplex weights therefore solves the same exact Vandermonde system. This rules out gaining maximal cancellation just by drifting the weights with \(T\) on a fixed bank whose gaps fail the parity test.

## Transfer of the sharp cutoff and comparison of rates

For a maximal-order bank, remove the common endpoint phase. The \(m\) real low-order moment coordinates and the total weight determine the weights invertibly: on the kernel of all lower moments the total weight is nonzero, as the unique barycentric vector after restoring the alternating signs is positive. Therefore arbitrary fixed real coefficients of orders \(0,\ldots,m-1\) in the scaled Taylor polynomial are available by small weight perturbations about the positive barycentric profile. As before the purely imaginary lower coefficients can be projected away after rotating the leading term to be real; what remains is a monic real parity polynomial in \(r=-\log y/2\). Its leading magnitude is \(2^m D(\alpha)\) in that coordinate.

Now apply the [balanced-tilt proof for alternating banks](grh_fejer_binomial_microheight_log_hierarchy_20261211.md). For clarity its inputs remain valid under this change: on a fixed compact prime-fraction interval the same polynomial norm equivalence localizes each minimizing scaled moment vector; the remainder after scaling is \(O((1+|\log y|^{m+1})/T)\) by Taylor along the real phase line, so the small-prime endpoint still has an integrable \(y^{-1/2}\) envelope. The mean's capacity remains bounded, while the individual moment multipliers are polynomially bounded in \(\log u\), allowing the same signed character Taylor transfer. The limiting cumulant and rate on the log-\((4+2m)\) scale are exactly those of the consecutive bank after replacing its factor \((\pi/2)^m\) in the amplitude by \(D(\alpha)\). In particular
\[
          A_*(\alpha)=\bigl[D(\alpha)\min_{P\in\mathcal P_m}
                                   \mathbf E|P(R)|\bigr]^{-2},
          \qquad R\sim\mathrm{Gamma}(2,1).
\]
The same conductor condition as there applies. Any nonconsecutive maximal-order bank has lower cutoff. At fixed \(A\), its limiting rate is the consecutive-bank rate at threshold \((\pi/2)^m/D(\alpha)<1\), since its entire limiting cumulant scales in the tilt. Thus the consecutive bank is extremal for rates as well as the transition constant (no strict comparison is asserted when both rates are infinite).

The replay checks exact lower-moment cancellation to numerical tolerance, positivity, and the strict leading-coefficient comparison for 120 small odd-gap banks. Neither the classification nor the comparison depends on that finite list.

```js
function read(a){
 const m=a.length-1,raw=a.map((x,j)=>1/a.reduce((p,y,k)=>k===j?p:p*(x-y),1)),S=raw.reduce((p,x)=>p+Math.abs(x),0),w=raw.map(x=>Math.abs(x)/S);
 for(let k=0;k<m;k++){if(Math.abs(w.reduce((z,h,j)=>z+h*(-1)**j*a[j]**k,0))>1e-7)throw Error([a,k]);}
 let f=1;for(let k=2;k<=m;k++)f*=k;return 1/(S*f);
}
let count=0;for(let m=1;m<=4;m++){
 const min=(Math.PI/2)**m;
 for(let s=0;s<3**m;s++){const a=[0];let d=s;for(let j=0;j<m;j++){a.push(a.at(-1)+Math.PI*(1+2*(d%3)));d=Math.floor(d/3);}
 const r=read(a);if(r<min-1e-9||Math.abs(r-min)<1e-9&&s!==0)throw Error([a,r,min]);count++;}
}
console.log(count+' positive barycentric weight and strict cutoff checks');
```
