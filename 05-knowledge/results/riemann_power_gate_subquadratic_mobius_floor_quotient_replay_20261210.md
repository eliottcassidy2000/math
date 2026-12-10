# A subquadratic replay for the unsmoothed RH comparator

[Gauss's small-integer replay](riemann_unsmoothed_power_gate_quadratic_small_integer_replay_20261210.md) needs \(O(m^2)\) reads if the Möbius coefficients are treated as unknown signs. One can go below that without contradicting the coefficient-query bound: use the arithmetic relations among the actual signs. For fixed \(\ell\ge2\), the same known finite comparator can be approximated to \(O_\ell(m^{-2\ell})\), below its RH test scale, in
\[
 \widetilde O_\ell\!\left(m^{4\ell/(2\ell+1)}\right)
\]
integer arithmetic operations with \(O_\ell(\log m)\)-bit fixed-point operands. The square gate \(\ell=2\) therefore uses \(\widetilde O(m^{8/5})\), not \(m^2\). This is a better replay of the test, not a way to prove its bound.

## Use weighted Möbius recursion at the grouped outer boundaries

Put \(T=m^2,\ N=T^\ell\), and
\[
 F(x)=\sum_{d\le x}\mu(d)d^{-\ell},\qquad H_j=\sum_{k\le j}k^{-\ell}.
\]
The exact sample is \(W(N)=\sum_{d\le T}\mu(d)d^{-\ell}H_{\lfloor N/d^\ell\rfloor}\). Set \(S=\lfloor T^{2\ell/(2\ell+1)}\rfloor\). Sieve and evaluate the terms with \(d\le S\) explicitly. For \(d>S\), group equal \(j=\lfloor N/d^\ell\rfloor\), of which at most \(Q=\lfloor N/(S+1)^\ell\rfloor\) occur. Their endpoints are
\[
 u_j=\left\lfloor(N/j)^{1/\ell}\right\rfloor,
 \qquad
 H_j\,\big[F(u_j)-F(\max(S,u_{j+1}))\big].
\]
These group weights require \(F\) at only \(O(Q)\) high arguments. The divisor cancellation \(\mu*1=\mathbf1_{\{1\}}\) gives the closed recurrence
\[
 F(x)=1-\sum_{k=2}^{\lfloor x\rfloor} k^{-\ell}F(\lfloor x/k\rfloor).
\]
Use the precomputed prefixes for \(x\le S\). For every high \(x\), group equal floor quotients in the sum, multiplying each by a difference of two harmonic prefixes, and memoize the result.

Starting with endpoint \(u\), every high recursive argument is of the form \(\lfloor u/j\rfloor>S\), by the floor-quotient composition identity. At such a state quotient grouping costs \(O(\sqrt{u/j})\). Hence even counting each endpoint's workload separately, the total high work is
\[
 O\!\left(\sum_{j\le Q+1}\frac{u_j}{\sqrt S}\right)
 =O_\ell\!\left(\frac{T}{\sqrt S}Q^{1-1/\ell}\right)
 =O_\ell\!\left(\frac{T^\ell}{S^{\ell-1/2}}\right).
\]
Balancing this with \(S\) gives the claimed power. Logarithmic factors cover the sieve replay and integer roots. No \(\mu(d)\) above \(S\) is read separately.

## Stable fixed-point arithmetic

Use \(B=T^{\ell+5}\). For \(j\le S\) store the harmonic prefix scaled by \(B\), rounding each reciprocal once. For \(j>S\), subtract the tails at \(S\) and \(j\) using
\[
 R(x)=\frac{x^{1-\ell}}{\ell-1}-\frac1{2x^\ell}
                        +\frac{\ell}{12x^{\ell+1}},
 \qquad H_j=H_S+R(S)-R(j)+O_\ell(S^{-\ell-3}),
\]
by Euler–Maclaurin. Uniform harmonic error is \(\delta_H=O_\ell(S/B+S^{-\ell-3})\). Each grouped recurrence has \(O(\sqrt T)\) coefficients, whose exact absolute sum is at most \(\zeta(\ell)-1<1\). The approximated sum of absolute coefficients is bounded by the same constant plus \(O(\sqrt T\,\delta_H)\); for large \(T\) the recursion is still a strict contraction. Induction gives a uniform bound on the approximated \(F\)'s and then error \(O_\ell(\sqrt T(\delta_H+B^{-1}))\), including the low-prefix error. Multiplying by at most \(Q=O(\sqrt T)\) outer intervals preserves error \(O_\ell(T\delta_H+T/B)=O_\ell(T^{-\ell})\), because \(S^{\ell+3}\gg_\ell T^{\ell+2}\) for \(\ell\ge2\). Low explicit terms add at most \(O_\ell(\delta_H+S/B)\). The final scaled integer \(U\) thus has \(U/B=W(N)+O_\ell(N^{-1})\); comparing \(U\) and \(B\) with the specified one-sided envelope tests the same assertion as the unrounded rational sample.

## Replay

For practical inputs this JavaScript keeps admitted loop indices as exact Numbers and values as BigInts. For indices beyond the safe-integer range, the same arithmetic algorithm can use integer indices throughout. The sieve here uses the divisor recurrence rather than a linear sieve; its logarithmic overhead is already included.

```js
function comparator(m,ell){
 const T=m*m, t=BigInt(T), L=BigInt(ell), N=t**L, B=t**(L+5n);
 function root(y,p,hi){let a=0n,b=BigInt(hi)+1n;while(b-a>1n){let c=(a+b)>>1n;if(c**p<=y)a=c;else b=c;}return Number(a);}
 const S=Math.max(1,root(t**(2n*L),2n*L+1n,T)), mu=new Int32Array(S+1);mu[1]=1;
 for(let i=1;i<=S;i++)for(let j=2*i;j<=S;j+=i)mu[j]-=mu[i];
 const H=[0n],M=[0n];
 for(let j=1;j<=S;j++){const x=BigInt(j)**L;H.push(H[j-1]+B/x);M.push(M[j-1]+BigInt(mu[j])*(B/x));}
 function tail(n){const x=BigInt(n);return B/((L-1n)*x**(L-1n))-B/(2n*x**L)+(B*L)/(12n*x**(L+1n));}
 const c=tail(S);
 function h(n){return n<=S?H[n]:H[S]+c-tail(n);}
 const cache=new Map();
 function f(n){
  if(n<=S)return M[n]; if(cache.has(n))return cache.get(n);
  let v=B;
  for(let d=2;d<=n;){const q=Math.floor(n/d),e=Math.floor(n/q);
   v-=((h(e)-h(d-1))*f(q))/B; d=e+1;
  }
  cache.set(n,v);return v;
 }
 let out=0n;for(let d=1;d<=S;d++)if(mu[d]){const x=BigInt(d)**L;out+=BigInt(mu[d])*(h(N/x)/x);}
 const qmax=Number(N/(BigInt(S+1)**L));
 for(let q=1;q<=qmax;q++){
  const a=Math.max(S,root(N/BigInt(q+1),L,T)),b=root(N/BigInt(q),L,T);
  if(a<b)out+=((f(b)-f(a))*h(q))/B;
 }
 return {out,B,S,memo:cache.size};
}
console.log(comparator(32, 2));
```
