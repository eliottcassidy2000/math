# Exact small-prime control for the next Camion curvature digit

Following the archive handoff, put $q=(2^{p-1}-1)/p$, $\epsilon=(2/p)$, and
\[
 D(n)=s(n)-[n\text{ odd}]2^{(n-1)/2},\qquad
 a_2(m)=D(m+2(p-1))-2\epsilon D(m+p-1)+D(m).
\]
The audited result gives $a_2(m)+p q X(m-2)\equiv0\bmod p^2$. For $m=3,4,5$ the marked single-pair statistic $X(m-2)$ is $4,36,680$ respectively. Use the **full** $q\bmod p^2$ for the subtraction, as supplied also by the normalized adjacent norm congruence. The resulting residual $\bigl(a_2(m)+p q X(m-2)\bigr)/p^2\bmod p$ is:

| $p$ | $m=3$ | $m=4$ | $m=5$ |
|---:|---:|---:|---:|
| 7 | 1 | 0 | 3 |
| 11 | 4 | 10 | 10 |
| 13 | 10 | 12 | 9 |
| 17 | 2 | 7 | 7 |

This is finite-exact, not a Bernoulli law. In particular simply using the improved norm readout for the already-known first curvature does **not** make the next residual disappear. The next step remains identifying the marked statistic (or a congruence obstruction) for these residuals.

Replay uses the strong-component recurrence $s_n=T_n-\sum_{j=1}^{n-1}\binom nj s_jT_{n-j}$, with $T_n=2^{\binom n2}$. This follows from the unique ordered decomposition into strong components. It evaluates only up to $5+2(p-1)$ and works modulo $p^3$ throughout.

```js
for(const p of [7,11,13,17]){
 const P=BigInt(p),M=P**3n, mod=x=>(x%M+M)%M;
 function pow(x,e){let a=1n;while(e){if(e&1n)a=a*x%M;x=x*x%M;e>>=1n;}return a;}
 const T=[1n],S=[0n],pas=[1n];
 for(let n=1;n<=5+2*(p-1);n++){
  T[n]=pow(2n,BigInt(n*(n-1)/2));pas.push(1n);
  for(let j=n-1;j>=1;j--)pas[j]=mod(pas[j]+pas[j-1]);
  let v=T[n];for(let j=1;j<n;j++)v=mod(v-pas[j]*S[j]*T[n-j]);S[n]=v;
 }
 const D=n=>mod(S[n]-(n%2?pow(2n,BigInt((n-1)/2)):0n));
 const eps=pow(2n,BigInt((p-1)/2))%P===1n?1n:-1n;
 const q=(pow(2n,BigInt(p-1))-1n)/P;
 const r=[3,4,5].map((m,i)=>{
  const a2=D(m+2*(p-1))-2n*eps*D(m+p-1)+D(m);
  const u=mod(a2+P*q*[4n,36n,680n][i]);
  if(u%P**2n)throw Error("first curvature");
  return Number(u/P**2n);
 });
 console.log(p,r);
}
```
