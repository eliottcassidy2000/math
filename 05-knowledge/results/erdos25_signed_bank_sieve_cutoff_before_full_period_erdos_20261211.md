# Erdős #25: a signed bank sieve activates far before the full period

**PROVED.** A signed factorial-moment bracket for a rare prime-bank occupancy event has a sharp truncation-depth transition. It provides a density proof for antichain rules even when fine rules activate far below the full coarse period and every positive fractional dividing-cover tail still costs one. This is a structured criterion, not a solution to [Erdős #25](https://www.erdosproblems.com/25).

## 1. Two adjacent orders give an arithmetic bracket

Let \(B\) be a finite bank of distinct primes, one specified phase modulo \(p\) per prime, \(N_B(n)\) the number of matched phases, and \(j\ge1\) the required occupancy. For \(d\ge j\) put
\[
 P_{j,d}(n)=\sum_{k=j}^{d}(-1)^{k-j}\binom{k-1}{j-1}\binom nk.
\]
For \(d-j\) even this is a pointwise upper bound on \(1_{n\ge j}\); for \(d-j\) odd it is a lower bound. To see it for \(n\ge j\), factor \(\binom nj\) and use
\[
 \binom nk\binom{k-1}{j-1}=\binom nj\binom{n-j}{k-j}\frac jk.
\]
Then \(P_{j,d}\) is \(\binom nj j\int_0^1 t^{j-1}\) times the Taylor truncation of \((1-t)^{n-j}\) inside the integral. The full beta integral gives one and the Taylor remainder has alternating sign on \([0,1]\). Both sides vanish at \(n<j\). In particular for \(d=j+m,\ m\ge1\), the difference between the bounds at \(d,d-1\) is exactly \(\binom{j+m-1}{j-1}\binom{n}{j+m}\) in absolute value.

Put \(b_p=1/p\), \(e_k=\sum_{S\subset B,\ |S|=k}\prod_{p\in S}b_p\), and write \(\mu_B\) for the Haar probability \(N_B\ge j\). The Haar bracket width is
\[
 A_m=\binom{j+m-1}{j-1} e_{j+m}.
\]
For **arbitrary phases**, the integer count in each \(k\)-fold intersection differs from \(X\prod b_p\) by at most one through \(X\), by CRT. Thus the occupancy count through \(X\), divided by \(X\), lies within \(A_m+L_d/X\) of \(\mu_B\), where
\[
 L_d=\sum_{k=j}^d \binom{k-1}{j-1}\binom{|B|}{k}
       \le (d+1)(2|B|)^d .
\]
One must count the ordinary CRT intersections here, not separately activate or discard the *negative* terms of the sieve. Activation comes later as a restriction on what can imply a bank hit.

## 2. Exact transition in the Haar bracket width

Suppose \(\lambda=\sum b_p=\alpha j+o(1)\) with fixed \(0<\alpha<1\), and \(\max b_p\le j^{-3}\). The [rare-bank estimates](erdos25_fractional_face_covers_cost_one_rare_banks_erdos_20261211.md) give \(\mu_B\sim e^{-\lambda}\lambda^j/[(1-\alpha)j!]\). The same ordered-index repeat bound gives \(e_k\sim\lambda^k/k!\) uniformly for \(k\le Cj\) for any fixed \(C\). Hence for \(m=O(j)\),
\[
 \frac{A_m}{\mu_B}\sim(1-\alpha)\frac{j}{j+m}\frac{e^\lambda\lambda^m}{m!}.
\]
Let \(\rho>1\) solve \(\rho(\log\rho-1)=1\), so \(\rho\simeq3.59112148\). If \(m/\lambda\to x>0\), then
\[
 \frac1\lambda\log\frac{A_m}{\mu_B}\ \longrightarrow\ 1+x-x\log x .
\]
Thus the bracket width is exponentially smaller than the bank probability when \(x>\rho\), and exponentially larger when \(0<x<\rho\). This is the threshold of these **adjacent brackets**, not an optimality theorem over all signed polynomials. More precisely along any sequence with
\[
 v=m-\rho\lambda+\frac{\log\lambda}{2\log\rho}
\]
bounded, the width divided by \(\mu_B\) is
\[
 (1+o(1))\,\frac{1-\alpha}{(1+\alpha\rho)\sqrt{2\pi\rho}}\rho^{-v}.
\]
Indeed Stirling gives the exponent \(\lambda+m(1+\log(\lambda/m))-\tfrac12\log(2\pi m)+o(1)\); linearizing at \(\rho\lambda\) leaves slope \(-\log\rho\), with quadratic error \(O((\log\lambda)^2/\lambda)\). This form keeps the actual integer depth, including its rounding phase.

## 3. Replace the full period by the signed startup

For each bank take \(m=\lceil4\lambda\rceil\) and \(d=j+m\), and set \(T_B=\lceil L_d/\mu_B\rceil\). For all sufficiently large \(j\) and \(X\ge T_B\), the integer bank count is at most \(3\mu_B X\). Moreover \(T_B=Q_B^{o(1)}\) for \(Q_B=\prod_{p\in B}p\). In fact \(\log(1/\mu_B)=O(j)\), \(d=O(j)\), and \(|B|\gg j^4\) from the maximal mark size, so
\[
 \log T_B=O(j\log(2|B|))=o(|B|)\le o(\log Q_B).
\]
All estimates are uniform over the banks in this regime for fixed \(\alpha\).

Now consider disjoint banks of this form with summable Haar masses. Give the fine rules a witnessing \(j\)-tag in their bank, and suppose their modulus is at least \(T_B\), rather than at least \(Q_B\). If the full fine rules fill the union of bank events in Haar measure, the activated hit set has that union's natural density. Indeed a bank with \(X<T_B\) cannot supply an activated hit, and the universal \(3\mu_B X\) bound gives a summable late-bank upper tail. Finite unions of coarse banks give the periodic upper approximation; finite subunions of fine rules give the lower approximation with activation affecting only finitely many integers.

In the [unit fractional-cost construction](erdos25_fractional_face_covers_cost_one_rare_banks_erdos_20261211.md), keep the same replicated banks, phases and infinite private lifting, but now demand \(m_\mathrm{fine}\ge T_B\). One can put a genuine early rule below the full period in every bank: for \(S\) take the \(j\) smallest bank primes, so \(d_S\le Q_B^{j/|B|}\). In the reserved alternating list choose a fresh prime \(q\) above \(T_B\) and the largest earlier private prime. Bertrand's postulate gives a reserved prime within an absolute constant factor of this maximum (among two successive primes one is reserved). Schedule the next coarse bank above any past finite bound so that the earlier private primes are \(\le Q_B^{1/4}\). Then \(d_S q<Q_B\) for sufficiently large \(j\), and \(d_S q\ge T_B\). Add this rule and use new disjoint private banks thereafter as usual. It remains incomparable with the rest because its private prime is unique. The infinite lifting supplies Haar saturation for all phases consistent with the tags.

The fractional-cover lower proof depends only on Haar saturation and disjoint prime supports, not the start threshold. Therefore unit cost of every tail persists even after a finite-reciprocal deletion, while the signed count proves natural density with starts genuinely below the full period. This is an arithmetic certificate keeping finite-order signed coverage and activation together. It does not extract such a bank or startup structure from general input.

## Replay

The script checks 33,288 pointwise signed brackets, 24 integer CRT error bounds with mixed phases, and nine numerical checks of the rounding-phase formula. The infinite conclusions follow from the estimates above.

```js
const ck=x=>{if(!x)throw Error("failed")};
const C=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
function B(n,j,d){let v=0n;for(let k=j;k<=d;k++)v+=(k-j)%2?-C(k-1,j-1)*C(n,k):C(k-1,j-1)*C(n,k);return v;}
let brackets=0,crt=0;
for(let n=0;n<=72;n++)for(let j=1;j<=24;j++)for(let d=j;d<=j+18;d++){
 const b=B(n,j,d),v=BigInt(n>=j),gap=C(d,j-1)*C(n,d+1);
 ck((d-j)%2?b<=v&&v-b<=gap:b>=v&&b-v<=gap);brackets++;
}
const p=[3,5,7,11,13,17],a=[2,0,4,1,8,15],P=p.reduce((x,y)=>x*y,1);
for(const X of [1,36,301,9999])for(const j of [2,3])for(const d of [j,j+1,j+2]){
 let val=0n,exact=0n;
 for(let n=1;n<=X;n++){const k=p.filter((q,i)=>n%q===a[i]).length;val+=B(k,j,d);exact+=BigInt(k>=j);}
 let expected=0n,error=0n;
 for(let m=0;m<64;m++){
  let h=0,q=1;for(let i=0;i<6;i++)if(m>>i&1){q*=p[i];h++;}
  if(h<j||h>d)continue;
  const c=C(h-1,j-1);expected+=((h-j)%2?-c:c)*BigInt(P/q);error+=c;
 }
 const v=val*BigInt(P)-expected*BigInt(X);
 ck(v<=error*BigInt(P)&&v>=-error*BigInt(P)&&((d-j)%2?val<=exact:val>=exact));crt++;
}
let x=4;for(let i=0;i<20;i++)x-=(x*(Math.log(x)-1)-1)/Math.log(x);
function logFac(n){let s=0;for(let i=2;i<=n;i++)s+=Math.log(i);return s;}
let diagnostics=0;
for(const l of [128,1024,8192])for(const delta of [-3,0,3]){
 const m=Math.round(x*l-Math.log(l)/(2*Math.log(x))+delta),v=m-x*l+Math.log(l)/(2*Math.log(x)),j=2*l;
 const partial=.5*j/(j+m)*Math.exp(l+m*Math.log(l)-logFac(m));
 const lim=.5/(1+.5*x)/Math.sqrt(2*Math.PI*x)*x**(-v);
 ck(Math.abs(partial/lim-1)<.025);diagnostics++;
}
console.log({brackets,crt,diagnostics,x});
```
