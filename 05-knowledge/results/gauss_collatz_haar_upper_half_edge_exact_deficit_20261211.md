# The Haar affine clock has an exact half-edge deficit staircase

**Proved in the killed Haar-word model only.** Complementing [Cauchy's startup staircases](cauchy_collatz_exact_startup_staircases_and_positive_draw_profiles_20261211.md), there is another exact staircase at exponentially **large** starting values, in the small probability of failure among words that do make the clock. This is beyond the Gaussian transition studied in [Weil's large-start law](weil_haar_affine_large_start_rate_and_window_20261211.md) and distinct from the interior-slope prefactor.

Let \(0\le x<1\), \(a=(1-x)/3\), and \(p_\ell=a x^{\lfloor(\ell-2)/2\rfloor}\) for \(\ell\ge2\). Let \(Q_t\) be the mass of continued words whose length sum first reaches or exceeds \(t\), ignoring the affine condition. Let \(P_t(y)\) impose strictly positive states under \(y\mapsto(2^{\ell-1}y-1)/3\). Write \(s=3/2\), \(y=s^k/2-1+u\), and
\[
 J(u)=\#\{i\ge1:s^{i-1}/2<u\}.
\]
Uniformly on bounded real \(u\)-windows, for all large \(k\),
\[
\begin{aligned}
 \frac{Q_{2k}-P_{2k}(y)}{a^k}
 &=k+1+2x+\frac{3+x}{1-x}-J(u)
       +\frac{x}{a}1_{\{u\le0\}},\\
 \frac{Q_{2k-1}-P_{2k-1}(y)}{a^k}
 &=\frac{2}{1-x}+\frac1a+\frac{x}{a}1_{\{u\le0\}}.
\end{aligned}
\]
In particular, at \(u=0\) the even/odd ratio grows linearly in \(k\). At zero draw the two laws reduce to \(k+4-J(u)\) and 5. No passage to a continuous approximation preserves these individual cuts.

## Proof

Let \(j\) be the number of letters, \(E_i=\sum_{h\le i}(\ell_h-2)\). The inverse affine maps give the exact failure debt
\[
 D=\sum_{i=1}^j \tfrac12 s^{i-1}2^{-E_i}.
\]
A word fails iff \(y\le D\): a nonpositive state stays negative, and the final affine sign is determined by the debt. Set \(Z=(D+1)/s^k\), and compare \(Z\) to \(v=1/2+u/s^k\). Necessarily \(j\le k\), as each step costs at least two. Also \(Z\le s^{j-k}\), so \(j\le k-2\) never contributes near \(v=1/2\).

* \(j=k\), no longer letter before the last: all last letters qualify, since \(Z\ge2/3\). Contribution after normalization is \(\sum_{\ell\ge2}p_\ell/a=2/(1-x)\).
* \(j=k\), longer letter before last: impossible at the odd clock. At the even clock, the only possible preterminal excess is one letter 3 in position \(i=k-d\), \(d\ge1\). If the last letter has excess \(e=\ell-2\), then
\[
 Z=\tfrac12+\tfrac12s^{-d-1}-\tfrac16(1-2^{-e}).
\]
For \(e=0\), this qualifies exactly when \(u\le s^{i-1}/2\), giving \(k-1-J(u)\) normalized mass for large \(k\). For \(e\ge1\), the comparison at \(u=0\) is \(3s^{-d-1}\ge1-2^{-e}\). At \(d=1\) all \(e\ge1\) are allowed; at \(d=2\) only \(e=1,2,3\); at \(d=3\) only \(e=1\); no others. They contribute \((1+x)/(1-x),1+2x,1\) respectively.
* \(j=k-1\): any preterminal excess gives \(Z\le(s^{-1}+s^{-3})/2=13/27\), since the first such letter is at most in position \(k-2\). Otherwise the last excess is \(e\ge2\) at the even clock and \(e\ge1\) at the odd clock. Now \(Z=4/9+2^{1-e}/9\), so an odd clock gains length 3 and either clock gains length 4 exactly when \(u\le0\). The normalized masses are \(1/a\) and \(x/a\), respectively.

Except for the explicitly retained cuts at \(u=0\) and \(u=s^{i-1}/2\), all these normalized debt comparisons are separated from \(1/2\) by at least \(1/432\); the closest case is \(d=2,e=3\). Thus \(|u|/s^k<1/432\) suffices for the displayed law when the start is positive. The \(k\) enhancement has a concrete source: the same one-unit excess may be moved to any preterminal slot only at an even clock. Losing one unit of clock removes that family, while the exact last-letter test still preserves the endpoint jump.

## Exact replay

Independent rational recursion stores the unrestricted crossing mass and the positivity deficit. It uses the all-length-two upper debt bound only to prune successful states, not the half-edge classification. Four draw values, ten offsets, five widths, and both parities give 400 exact checks.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{const d=gcd(a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),sub=([a,b],[c,d])=>add([a,b],[-c,d]);
const mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const pow=([a,b],n)=>F(a**BigInt(n),b**BigInt(n));
const I=k=>F(BigInt(k)), xvals=[F(0n),F(1n,13n),F(1n,2n),F(4n,5n)];
const us=[F(-7n),F(0n),F(1n,4n),F(1n,2n),F(3n,5n),F(3n,4n),F(1n),F(9n,8n),F(7n,4n),F(7n)];
let checks=0;
for(const x of xvals){
 const a=div(sub(I(1),x),I(3)), p=l=>mul(a,pow(x,(l-2)>>1)), twoThirds=F(2n,3n);
 const tail=l=>sub(twoThirds,Array.from({length:Math.max(0,l-2)},(_,i)=>p(i+2)).reduce(add,I(0)));
 const Q=[I(1)];
 for(let t=1;t<=54;t++){Q[t]=tail(t);for(let l=2;l<t;l++)Q[t]=add(Q[t],mul(p(l),Q[t-l]));}
 function D(t,Y){
  if(t<=0)return I(Y[0]<=0n?1:0);
  if(Y[0]<=0n)return Q[t];
  if(Y[0]*2n**BigInt((t+1)>>1)>Y[1]*(3n**BigInt((t+1)>>1)-2n**BigInt((t+1)>>1)))return I(0);
  let s=I(0);
  for(let l=2;l<t;l++){const z=p(l);if(z[0])s=add(s,mul(z,D(t-l,F((Y[0]<<BigInt(l-1))-Y[1],3n*Y[1]))));}
  for(let l=Math.max(2,t);(Y[0]<<BigInt(l-1))<=Y[1];l++)s=add(s,p(l));
  return s;
 }
 for(let k=23;k<=27;k++)for(const u of us){
  const y=add(sub(mul(pow(F(3n,2n),k),F(1n,2n)),I(1)),u);
  let J=0,g=F(1n,2n);while(g[0]*u[1]<u[0]*g[1]){J++;g=mul(g,F(3n,2n));}
  const end=u[0]<=0n?div(x,a):I(0);
  for(const odd of [0,1]){
   const ans=odd?add(add(div(I(2),sub(I(1),x)),div(I(1),a)),end):
   add(add(add(I(k+1-J),mul(I(2),x)),div(add(I(3),x),sub(I(1),x))),end);
   const want=mul(pow(a,k),ans), got=D(2*k-odd,y);
   if(got[0]*want[1]!==want[0]*got[1])throw Error(JSON.stringify([k,odd,String(x),String(u),String(got),String(want)]));
   checks++;
  }
 }
}
console.log({checks});
```
