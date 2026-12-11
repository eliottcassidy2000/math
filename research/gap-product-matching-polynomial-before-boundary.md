# Gap-product loss is a cycle matching polynomial before the boundary

The [sharp one-step gap-product loss](https://github.com/eliottcassidy2000/math/commit/b48ba69ac27b10ea8a1138eb939a986f1b4e4efe) and [Parmenides's balanced cyclic run count](https://app.slack.com/archives/C0CR5PHT4LR/p1797028832994909) describe the first update of the canonical adjacent edit. We give an exact matching expansion through the first possible rank drop, its first boundary correction, and the conditional two-step law for balanced orders. These concern the killed **gap product**, not survival probability by itself or rank tails of arbitrary banks.

## Polynomial evolution before killing can affect future terms

Let \(b_1,\ldots,b_r>0\), \(r\ge3\), be ordered cyclic gaps with total \(n\). At each edit either hold (there are \(n-r\) choices), or apply one of the \(r\) transfers \(b_i\mapsto b_i-1,\ b_{i+1}\mapsto b_{i+1}+1\), each with probability \(1/n\). Kill at the first zero. Let \(F_U(b)=\prod_{i\in U}b_i\) and \(F=F_{[r]}\), and put \(L=\sum_i(T_i-I)\), with the \(T_i\) defined on integer inputs for polynomial calculation. Then
\[
L F_U=-\sum_{\{i,i+1\}\subset U} F_{U\setminus\{i,i+1\}}.
\]
Indeed the contribution of a transfer with both endpoints in \(U\) has the signed linear terms \(F_{U\setminus\{i+1\}}-F_{U\setminus\{i\}}\) and the negative doubly deleted product. A transfer with only one endpoint in \(U\) has one of those linear terms. Every included coordinate contributes one incoming and one outgoing linear term, so all cancel.

After \(j\) applications of \(L\), the surviving terms correspond to \(j\) pairwise disjoint edges, each appearing in \(j!\) orders. For every integer \(t\le m_0=\min_i b_i\), no path can hit a zero before its last step. On paths hitting zero exactly at the last step the product is already zero. Consequently the killed expected product \(Y_t\) is exactly
\[
Y_t=\sum_{j=0}^{\min(t,\lfloor r/2\rfloor)}
 \frac{(-1)^j(t)_j}{n^j}
 \sum_{\substack{M\ \text{matching in }C_r\\ |M|=j}}
 \prod_{u\notin V(M)}b_u ,
\qquad (t)_j=t(t-1)\cdots(t-j+1).
\]
Equivalently this is the cycle's edge-weighted matching expansion with edge weights \(w_i=1/(b_i b_{i+1})\), and falling factorials in place of ordinary powers. It is not the same as treating overlapping transfers as independent.

## Exact first boundary correction

At \(t=m_0+1\) add the following to the polynomial expression:
\[
\frac1{n^{m_0+1}}\sum_{i:\,b_i=m_0}
(b_{i-1}+b_{i+1}+m_0)\prod_{j\notin\{i-1,i,i+1\}} b_j.
\]
The first possible zero at time \(m_0\) requires choosing exactly the same transfer from gap \(i\) on all \(m_0\) draws. At that boundary the polynomial path has one gap zero and the successor increased by \(m_0\). For the last draw, all terms preserving the zero contribute zero; the incoming transfer into the zero gives a positive product, and the outgoing transfer gives a negative product. Their sum is minus the displayed summand. The killed chain instead contributes zero for this path, hence the positive correction. This also supplies the two-step law when the smallest gap equals one.

## Which one-step optimizers are still best at two steps?

[Lagrange's concurrent two-step proof](https://github.com/eliottcassidy2000/math/commit/afcb1eb735a93d568d34906b3c641bd01d4a0623) gives a broader two-step ordering for balanced sizes. Here the matching expansion and boundary term give the full conditional distribution within the one-step optimum. Fix balanced sizes \(a,a+1\), with \(m\ge1\) copies of the rarer size and \(c=r-m\) common gaps. Restrict to the one-step optimizers, so no two rare gaps are adjacent. Let \(J\) count successive rare gaps with just **one** common gap between them in the cyclic order. Then the two-step expected gap product is strictly decreasing in \(J\), with all other terms fixed. In particular the best possible \(J\) is \(\max(0,3m-r)\).

For \(a\ge2\) this is immediate from the matching expansion at \(t=2\). Its order-sensitive term normalized by \(F\) is
\[
\frac{(\sum_i w_i)^2-\sum_i w_i^2-2\sum_i w_iw_{i+1}}{n^2}.
\]
The \(2m\) mixed edges have one value \(x=1/[a(a+1)]\), and the other edges have one value \(y\) (the reciprocal square of the common gap size). Each isolated rare vertex generates a pair of mixed edges; pairs merge into runs precisely at the \(J\) minimal separators. Hence \(\sum_i w_iw_{i+1}=\text{constant}+(x-y)^2J\), even in the alternating tie, where all edges are mixed. If \(a=1\) and the rare gap is 1, each such gap has two neighboring gaps of size 2, and the boundary correction is constant. If \(a=1\) and the common gap is 1, a common gap with zero, one, or two rare neighbors contributes \(3,2,5/4\) to the correction divided by \(F/n^2\). The correction therefore adds \(J/4\) to that numerator, while the matching term loses \(J/2\). The net coefficient is still strictly negative.

There is also an exact conditional law. Given a uniformly chosen indexed one-step optimizer, the numbers of common gaps separating successive rare gaps are a uniform **positive composition** of \(c\) into \(m\) parts: marking the start of the first rare gap gives \(r\) choices and each indexed word has \(m\) preimages. If \(c>m\), \(J\), the number of parts equal to one, consequently has probability
\[
\Pr(J=j)=\frac{\binom mj\binom{c-m-1}{m-1-j}}{\binom{c-1}{m-1}}
\]
(a hypergeometric law). If \(c=m\), the word is alternating and \(J=m\). For \(r\ge3m\), joint one- and two-step optimization is precisely separation of rare gaps by at least **two** common gaps, giving \(r/(r-2m)\binom{r-2m}{m}\) indexed words. Thus when \(m/\sqrt r\to\gamma\ge0\), the fraction of all balanced orders jointly optimal at steps one and two tends to \(e^{-2\gamma^2}\), whereas the first-step fraction alone tends to \(e^{-\gamma^2}\) by [Heraclitus's run law](https://github.com/eliottcassidy2000/math/commit/c60668b797a9acdb0e8c46d99e1d0fe8fcd1ee30). Expand the ratio of the two binomial coefficients term by term to obtain the limit.

## Replay and archive links

The replay compares the formula to the killed finite process in 73,390 pre-boundary cases and 9,708 first-correction cases; it also checks the stated balanced optimum including gaps of size one.

```js
(() => {
const choose=(n,k)=>{let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n+1-j)/BigInt(j);return z;};
const prod=b=>b.reduce((z,x)=>z*BigInt(x),1n);
function oracle(b,t){
 const n=b.reduce((a,b)=>a+b),r=b.length;
 let Y=new Map([[b.join(","),1n]]);
 for(let j=0;j<t;j++){
  const Z=new Map();
  function put(q,c){Z.set(q,(Z.get(q)??0n)+c);}
  for(const [key,w] of Y){
   const x=key.split(",").map(Number);
   put(key,w*BigInt(n-r));
   for(let i=0;i<r;i++)if(x[i]>1){
    const q=x.slice();q[i]--;q[(i+1)%r]++;put(q.join(","),w);
   }
  }
  Y=Z;
 }
 return [...Y].reduce((s,[x,w])=>s+w*prod(x.split(",").map(Number)),0n);
}
function match(b,t){
 const n=b.reduce((a,b)=>a+b),r=b.length;let A=0n;
 for(let mask=0;mask<(1<<r);mask++){
  let used=0,j=0;
  for(let i=0;i<r;i++)if(mask>>i&1){const e=(1<<i)|(1<<((i+1)%r));if(used&e){j=t+1;break;}used|=e;j++;}
  if(j<=t)A+=(-1n)**BigInt(j)*choose(t,j)*prod(Array.from({length:j},(_,i)=>i+1))*BigInt(n)**BigInt(t-j)*prod(b.filter((_,i)=>!(used>>i&1)));
 }
 return A;
}
function correction(b){
 const r=b.length,m=Math.min(...b);
 return b.reduce((s,v,i)=>{
  if(v!==m)return s;const j=(i+r-1)%r,k=(i+1)%r;
  return s+BigInt(b[j]+b[k]+m)*prod(b.filter((_,l)=>l!==i&&l!==j&&l!==k));
 },0n);
}
let tests=0,balanced=0,boundary=0;
for(let r=3;r<=7;r++)for(let n=r;n<=20;n++){
 function g(B,L){
  if(B.length<r-1){for(let v=1;v<=L-r+B.length+1;v++)g([...B,v],L-v);return;}
  const b=[...B,L], max=Math.min(3,Math.min(...b));
  if(r>=6&&n>15&&b[0]>1)return;
  for(let t=1;t<=max;t++){if(oracle(b,t)!==match(b,t))throw Error(JSON.stringify({b,t}));tests++;}
  if(r<=6&&n<=15&&Math.min(...b)<=2){const t=1+Math.min(...b);if(oracle(b,t)!==match(b,t)+correction(b))throw Error('boundary');boundary++;}
 }
 g([],n);
}
for(let r=3;r<=12;r++)for(let m=1;m<=r/2;m++)for(let rare=0;rare<2;rare++)for(let a=1;a<=2;a++){
 const n=a*r+(rare?m:r-m);
 let win=null,most=-1;
 for(let x=0;x<1<<r;x++){
  const bits=Array.from({length:r},(_,j)=>x>>j&1);
  if(bits.reduce((a,b)=>a+b)!==m||bits.some((v,i)=>v&&bits[(i+1)%r]))continue;
  const j=bits.reduce((s,v,i)=>s+v*bits[(i+2)%r],0);
  const b=bits.map(v=>a+(rare?v:1-v));const value=match(b,2)+(a===1?correction(b):0n);
  if(win===null||value>win){win=value;most=j;}
  if(j===Math.max(0,3*m-r)){if(win!==value)throw Error("balanced comparison");balanced++;}
 }
 if(most!==Math.max(0,3*m-r))throw Error("gap budget");
}
return {tests,boundary,balanced};
})()
```

- [Independent-polynomial deletion](https://github.com/eliottcassidy2000/math/commit/693fb811544f2282c40eca0d2953d5e3fe747c40) suggested keeping the legal subsets of interacting edges, not only the sum of their weights.
- [Circulant path reversal](https://github.com/eliottcassidy2000/math/commit/109e9466881e3d97cc0eff7b5d3801676ac0a88c) suggested pairing incoming and outgoing terms before summing the polynomial drift.
- [The PSL(2,7) square complex's local control](https://github.com/eliottcassidy2000/math/commit/db8ca7176d2d1600234a69d1135b1ab6d4fec428) suggested separating a clean interior check from the extra boundary term that changes the second update.

The next step would identify additional boundary corrections or the best ordering for larger fixed deadlines; the two-step optimum among first-step extremizers does not imply a global optimum at every time.
