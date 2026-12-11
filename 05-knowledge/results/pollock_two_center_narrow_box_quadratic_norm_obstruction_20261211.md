# The locally universal Pollock half-step fails in the narrow integer box

[Two adjacent half-step centers](pollock_independent_adjacent_centers_exact_local_gate_20261211.md) remove every congruence obstruction when the radii and singleton are allowed to lift freely. They do **not** repair the positive-box problem. In the prime-centered odd bank of [Cauchy's common-center desert](cauchy_pollock_logarithmic_common_center_desert_20261211.md), write
$$
 N=5T(m)+m\Delta/2,\qquad m\ \text{large prime},\qquad
 \Delta\asymp m^{2/3},\qquad \Delta\equiv12\pmod{16}.
$$
The published bank's defect class $220\bmod192K$ has exactly this last property. Let all five actual indices lie within $H=o(\sqrt m)$ of $m$. Then **no representation using two reflected pairs is possible if one of their centers is exactly $m$**, regardless of the other center within that box. This includes the locally universal pair of centers $m,m+\tfrac12$.

More generally let the two centers be $m+s/2,m+t/2$ with $|s|,|t|\le A\le2H$, and assume $A\le m^{1/3-\eta}$ for fixed $\eta>0$. Uniformly at each prime $m$, the number of distinct defects in the bank which can occur in the box is, for every $\epsilon>0$,
$$
                 O_{\eta,\epsilon}\left(
                    m^\epsilon A^2(1+AH^2/m)\right).
$$
For example if $H\le m^{5/12}$, then $A\le m^{5/18-\eta}$ gives power-small coverage, even though the two centers are independent and each has many possible values. The full Pollock problem and charts with larger shifts or larger radii are not excluded.

## The actual height forces exact sum balance

Write the offsets of the five arguments from $m$ as $u_i$. In the cubic expansion the term with $\sum u_i$ has coefficient $(3m^2-1)/6$. The norm and cubic terms have total size $O(mH^2+H^3)=o(m^2)$, and the bank's excess height is $O(m^{5/3})=o(m^2)$. Since the total offset is integral, it must actually be zero. Consequently the five offsets have the form
$$
          k,\ s-k,\ l,\ t-l,\ -s-t .
$$
Put $U=k(k-s)$, $V=l(l-t)$, and $S=s^2+t^2+st$. The norm and cubic sums give the **exact** equation
$$
 m\,[\Delta-2(U+V+S)]=sU+tV-st(s+t).
$$

When $s=0$ and $t\ne0$, the prime $m$ must divide $V$, since $0<|t|<m$. But $|V|\le H^2=o(m)$, so $V=0$: the moved pair contains an actual index $m$. The defect is then $2(k^2+t^2)$, impossible for $\Delta\equiv12\bmod16$ because $\Delta/2\equiv6\bmod8$ is not a sum of two squares. The $t=0$ case is symmetric; when both vanish the same sum-of-two-squares obstruction applies directly.

There are two other degeneracies. If $s=t\ne0$, reduction modulo $m$ gives $m\mid U+V-2s^2$, and this expression is $o(m)$. Thus $\Delta=10s^2$, impossible modulo 16. If $s=-t\ne0$, it gives $m\mid U-V$, hence $U=V$. Then $\Delta=(2k-s)^2+s^2$, also impossible modulo 16. In particular the Pell-type argument below never has to count an unrestricted degenerate line.

## One quotient digit leaves a quadratic norm fibre

For nondegenerate $s,t$, put
$$
     h=[sU+tV-st(s+t)]/m\in\mathbb Z,\qquad |h|\ll AH^2/m.
$$
Completing the two squares gives
$$
 s(2k-s)^2+t(2l-t)^2
       =(s+t)(s^2+3st+t^2)+4mh=:K.
$$
The cubic term before $4mh$ is nonzero: $s+t\ne0$, and the quadratic $s^2+3st+t^2$ has no nonzero rational zero. Its size is $O(A^3)=o(m)$, so it cannot be canceled by the nonzero multiple $4mh$. Hence $K\ne0$ for every admissible quotient.

For fixed $s,t,h$, set $X=s(2k-s)$, $Y=2l-t$. Then
$$
                         X^2-(-st)Y^2=sK\ne0.
$$
There are $O_\epsilon(m^\epsilon)$ solutions in the prescribed box, uniformly in those parameters. If $-st$ is a positive square, factor the left side and use the signed-divisor bound. Otherwise remove the square factor from $-st$ and view the equation as an integral-element norm in the corresponding real or imaginary quadratic field. Every such element generates an ideal dividing $(sK)$. The number of ideal divisors above the rational prime power $p^e$ is at most $(e+1)^2$, so there are at most $\tau(|sK|)^2=m^{o(1)}$ ideal candidates. In an imaginary quadratic field there are at most six units. In a real quadratic field the two embedding magnitudes are $O(AH)$ from the box, and since their product is the nonzero integer $sK$, neither magnitude is smaller than a reciprocal polynomial in $m$. Powers of the fundamental unit therefore contribute $O(\log m)$ associates; its positive generator is bounded below by the golden ratio uniformly, from its integral trace and norm $\pm1$. Requiring the element to lie in the original order or satisfy the original parity can only reduce the count.

Each solution fixes $\Delta$ by the exact equation. Count $O(A^2)$ offset pairs, $O(1+AH^2/m)$ quotient digits, and $m^{o(1)}$ solutions per norm fibre. This proves the displayed bound. The restriction $A^3=o(m)$ removes precisely the possible zero-norm row; reaching that scale calls for a new argument.

## Replay

The integer replay checks 986,268 offset configurations at four prime centers against the full five-term sum, the quotient/norm identity, and the four degenerate regimes. It counts 192 surviving bank-residue configurations, all nondegenerate. The uniform divisor bound, not the finite replay, gives the asymptotic statement.

```js
const T=x=>(x*x*x-x)/6;
let diagrams=0,integral=0,bankHits=0,special=0;
for(const m of [1009,2003,4001,8009]){
  const H=Math.floor(1.35*Math.cbrt(m)), A=6;
  const targetLow=Math.ceil(m**(2/3)/2), targetHigh=Math.floor(m**(2/3));
  for(let s=-A;s<=A;s++)for(let t=-A;t<=A;t++){
    if(Math.abs(s+t)>H)continue;
    for(let k=-H;k<=H;k++)if(Math.abs(s-k)<=H)
      for(let l=-H;l<=H;l++)if(Math.abs(t-l)<=H){
        const u=k*(k-s),v=l*(l-t),q=s*s+t*t+s*t,
            J=s*u+t*v-s*t*(s+t),K=(s+t)*(s*s+3*s*t+t*t);
        const offsets=[k,s-k,l,t-l,-s-t];
        const twice=2*(offsets.reduce((a,j)=>a+T(m+j),0)-5*T(m));
        if(twice!==2*m*(u+v+q)+J)throw Error("expansion");
        const delta=twice/m;
        if(s*(2*k-s)**2+t*(2*l-t)**2!==K+4*J)throw Error("Pell");
        if(J%m===0){
          integral++;
          if(delta%1!==0)throw Error("defect integer");
          if(delta>=targetLow&&delta<=targetHigh&&delta%16===12){
            bankHits++;if(!s||!t||s===t||s===-t)throw Error("special bank hit");
          }
          if(!s||!t||s===t||s===-t){
            if(J!==0)throw Error("special gate");special++;
          }
        }
        diagrams++;
      }
  }
}
console.log({diagrams,integral,bankHits,special});
```
