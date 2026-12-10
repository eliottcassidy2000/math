# Isolate the two-edge response inside the mixed second Camion difference

The [top-even Mahler formula](slack_seminar_camion_top_even_mahller_heat_flow_20261210.md) reads disjoint pairs. The quadratic **base** response of the second difference sees one more configuration. This separates it from the transport terms in the [numeric residual](slack_seminar_camion_third_digit_small_control_20261210.md).

Fix $p\ge5$, $m\ge5$, $\tau=p-1$, and vary the base as $a=\omega(2)(1+pt)$ with $t\in\mathbb Z_p$. Define $D_a(n)$ by replacing 2 with $a$ in both the tournament total-count series and the circulant subtraction. Let $a_2^{[t]}(m)$ be the second normalized $l$-difference of $D_a(m+\tau l)$. Work modulo $p^3$ in this base family. Put
\[
\begin{aligned}
 Z_3(s)&=s![x^s]\frac{3T'''(x)}{T(x)^2},\\
 Z_4(s)&=s![x^s]\left(\frac{3T^{(4)}(x)}{T(x)^2}
           -\frac{6(T''(x))^2}{T(x)^3}\right),
\end{aligned}
\]
with divided-power coefficients and the original base-2 total series $T$. Then
\[
 [t^2]\,a_2^{[t]}(m)\equiv p^2
 \left((m-2)Z_3(m-3)+\binom{m-2}{2}Z_4(m-4)
 -[m\text{ odd}]\frac{2^{(m-1)/2}}4\right)\pmod {p^3}.
\]
The notation $[t^2]$ means the coefficient of the degree-at-most-two polynomial representing this family modulo $p^3$. No division by a potentially zero Fermat quotient is needed.

**Proof.** At order $(pt)^2$ the total series marks two distinct unordered pairs. A triple of incident endpoints contributes $3\binom n3$ possibilities; four disjoint endpoints contribute $3\binom n4$. Thus the second coefficient of the total series is $x^3 A'''/2+x^4 A^{(4)}/8$, where $A=T_{\omega(2)}$. Its first coefficient is $x^2 A''/2$. Inversion to the strong series gives
\[
 \frac{x^3}{3!}\frac{3A'''}{A^2}
 +\frac{x^4}{4!}\left(\frac{3A^{(4)}}{A^2}
                         -\frac{6(A'')^2}{A^3}\right)
\]
in the $p^2t^2$ term. Along the normalized $l$ progression the residual shifted Hurwitz coefficients are constant mod $p$, by the same unit-node argument as the archived first curvature; $m-4\ge1$ removes nonunit nodes. The second difference of $\binom{m-l}{r}$ at zero is $\binom{m-2}{r-2}$. This gives the two displayed statistics, with $A\equiv T\bmod p$. The circulant term is absent for even $m$. For odd $m$ its order-$p^2t^2$ term is the constant Teichmüller weight times $\binom{(m-1+\tau l)/2}{2}$, whose second difference is $\tau^2/4\equiv1/4$. Subtract it to finish.

Thus the top fourth difference sees only the matching statistic $Z_4$, but the second-difference base response sees $Z_3$ as well. The base-zero and base-linear terms are separate transport data. Equivalently, evaluations at $t=0,1,2$ isolate the response with $(a_2^{[2]}-2a_2^{[1]}+a_2^{[0]})/(2p^2)\bmod p$; those evaluations cannot confuse the mixed terms with a Bernoulli correction.

## Constant and linear terms of the corrected residual

Let $R(t)=(a_2^{[t]}(m)+p q_a(p)X(m-2))/p^2\bmod p$, where $q_a(p)=(a^{p-1}-1)/p$. Denote $X=X(m-2)$, let $\widetilde X$ be the one-pair statistic computed with the Teichmüller total series $A=T_{\omega(2)}$, and set
\[
 X_0=\widetilde X(m-2),\qquad
 L=\frac{\epsilon^{-1}\widetilde X(m+\tau-2)-X_0}{p}\bmod p.
\]
Then
\[
 [t^0]R=a_2^{[0]}(m)/p^2,\qquad
 [t]R=(X_0-X)/p-X+(4-2m)L.
\]
Its $t^2$ coefficient is the bracket in the main formula plus $X$, which comes from $q_a(p)\equiv\tau t+p\binom{\tau}{2}t^2\bmod p^2$.

For the linear term, along the progression the normalized $\widetilde X$ is $X_0+plL\bmod p^2$ by the unit-frequency expansion. The grade-one strong series multiplies it by $pt\binom{m+\tau l}{2}$. The two needed second differences are $\tau^2$ and $\tau(2m+3\tau-1)$ for the binomial and $l$ times that binomial, respectively. In the corrected residual, $\tau^2X_0+\tau X=\tau^2(X_0-X)+p\tau X$. This gives the displayed slope. The circulant's degree-one marking term has zero second difference. Thus the base-linear part is a *one-mark transport* observable, distinct from both the unmarked second moment and the genuine two-mark term.

As a check, the following replay verifies the full three-term polynomial at $t=0,1,2,3$, for $m=5,6,7$ and $p=7,11,13,17$. Every check passed.

```js
const check = function check(p){
 const P=BigInt(p),M=P**3n,tau=p-1,mod=x=>(x%M+M)%M;
 function pow(x,e){let a=1n;x=mod(x);while(e){if(e&1n)a=a*x%M;x=x*x%M;e>>=1n;}return a;}
 const pas=[[1n]];for(let n=1;n<=9+2*tau;n++){const b=pas[n-1];pas.push(Array.from({length:n+1},(_,i)=>mod((b[i]??0n)+(b[i-1]??0n))));}
 function count(a){
  const T=pas.map((_,n)=>pow(a,BigInt(n*(n-1)/2))),I=[1n];
  for(let n=1;n<T.length;n++){let z=0n;for(let j=1;j<=n;j++)z=mod(z-pas[n][j]*T[j]*I[n-j]);I[n]=z;}
  const D=n=>mod(-I[n]-(n%2?pow(a,BigInt((n-1)/2)):0n));
  const eps=pow(a,BigInt(tau/2))%P===1n?1n:-1n;
  const a2=m=>mod(D(m+2*tau)-2n*eps*D(m+tau)+D(m));
  const mul=(V,W,k)=>Array.from({length:k+1},(_,n)=>mod(pas[n].reduce((z,b,j)=>z+b*V[j]*W[n-j],0n)));
  const k=5+tau,I2=mul(I,I,k),I3=mul(I2,I,k),X=mul(T.slice(2),I2,k),Z3=mul(T.slice(3),I2,k),U=mul(T.slice(4),I2,k),V=mul(mul(T.slice(2),T.slice(2),k),I3,k);
  return {a2,X,Z3,U,V,eps};
 }
 const omega=pow(2n,P**2n),base=count(2n),A=count(omega),rows=[];
 for(const m of [5,6,7]){
  const x=base.X[m-2],x0=A.X[m-2],l=mod(A.eps*A.X[m-2+tau]-x0)/P;
  const c0=A.a2(m)/P**2n,c1=mod(x0-x)/P-x+BigInt(4-2*m)*l;
  let c2=x+3n*BigInt(m-2)*base.Z3[m-3]+BigInt((m-2)*(m-3)/2)*(3n*base.U[m-4]-6n*base.V[m-4])-(m%2?pow(2n,BigInt((m-1)/2))*pow(4n,P**2n*(P-1n)-1n):0n);
  const checks=[];
  for(const t of [0n,1n,2n,3n]){
   const a=mod(omega*(1n+P*t)),C=count(a),q=(pow(a,BigInt(tau))-1n)/P,actual=mod(C.a2(m)+P*q*x);
   if(actual%P**2n||mod(actual/P**2n-(c0+c1*t+c2*t*t))%P)throw Error("response");
   checks.push(Number(actual/P**2n));
  }
  rows.push([m, Number(mod(c0)%P),Number(mod(c1)%P),Number(mod(c2)%P),checks]);
 }
 return {p,rows};
};
for(const p of [7,11,13,17]) console.log(check(p));
```
