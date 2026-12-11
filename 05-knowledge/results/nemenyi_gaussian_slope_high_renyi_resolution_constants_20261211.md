# High-order slope entropy remembers how many top bits were dropped

The [logarithmic slope-rank profile](https://github.com/eliottcassidy2000/math/commit/5038feba08b16ee72603237179b4a7f7c8db8b7a) and [growing-register Shannon law](https://app.slack.com/archives/C0CR5PHT4LR/p1797013757589069) describe the bulk of the dyadic corner distribution. For every fixed Rényi order \(\alpha>1\), the dominant contributions come instead from **fixed primitive certificate fractions**. The moments have an exact constant, and dropping even one high bit changes it.

Let \(Q=2^h\), \(R=2^{h-\ell}\) and let \(W_r\) count the geometric corners reporting residue \(r\) modulo \(R\), with slope \(-c/a\). Assume \(R\ge Q^\gamma\) for some fixed \(\gamma>0\). Then, if \(\ell\) is fixed or tends to infinity,
\[
 Q^{-\alpha}\sum_r W_r^\alpha \ \longrightarrow\
 K_{\ell,\alpha}\,
 \frac{\zeta_{\mathrm{odd}}(\alpha)^2}{\zeta_{\mathrm{odd}}(2\alpha)},\qquad
 \zeta_{\mathrm{odd}}(s)=(1-2^{-s})\zeta(s),
\]
where
\[
 K_{\ell,\alpha}
 = (1-2^{-\ell-1})^\alpha
   +2^{\ell(\alpha-1)-1}\sum_{j>\ell}2^{(1-2\alpha)j},
 \qquad K_{\infty,\alpha}=1.
\]
Thus if \(T_Q\) is the total corner count, the normalized Rényi entropy is
\[
 H_\alpha=\frac{\alpha}{\alpha-1}\log(T_Q/Q)
            -\frac{\log\!\left(K_{\ell,\alpha}\zeta_{\mathrm{odd}}(\alpha)^2/
                       \zeta_{\mathrm{odd}}(2\alpha)\right)}{\alpha-1}+o(1).
\]
The census gives \(T_Q\asymp Q\log^2 Q\), so fixed-order Rényi entropy grows like \(2\alpha\log\log Q/(\alpha-1)\), not on the Shannon scale. At order two the full-register moment constant is \(27/56\), versus \(3/2\) when the number of dropped bits diverges. No assertion is made about subpolynomial \(R\) here.

## The large atoms, including the highest bits

Use the unique positive certificate \(Q=g(ax+cy)\) for \(ac>Q\), with \(g=2^j\), \(x,y\) odd and coprime, as in the source. For fixed \(g,x,y\), the odd positive solutions live in one progression for \(a\) of step \(2y\) over a length \(Q/(gx)+O(1)\). Removing \(ac\le Q\) cuts off only \(O_{g,x,y}(1)\) endpoints. There are therefore \(Q/(2gxy)+O_{g,x,y}(1)\) corners.

The full slope satisfies
\[
 r=xy^{-1}-(Q/g)(ay)^{-1}\pmod Q.
\]
For \(g=1\) all these corners report the single fraction \(x/y\bmod Q\), of weight \(Q/(2xy)+O(1)\). For \(g\ge2\), the step \(2y\) visits all odd \(a\)-classes modulo \(g\) with equal frequency. The full slope has \(g/2\) lifts of weight \(Q/(g^2xy)+O(1)\) apiece, each offset from \(x/y\) of exact dyadic valuation \(h-j\). On truncation all layers \(j\le\ell\) combine at the unshifted fraction, of normalized weight \((1-2^{-\ell-1})/(xy)\). For \(j>\ell\), there are \(2^{j-\ell-1}\) distinct projected lifts each of weight \(2^\ell/(2^{2j}xy)\) in units of \(Q\). These retained layers are disjoint by their offset valuations. Distinct fixed fractions are also disjoint for sufficiently large \(h\): a collision would make their fixed nonzero cross determinant divisible by an unbounded power of two. Taking \(\alpha\)-powers gives the displayed factor \(K\). In the diverging-\(\ell\) case, each finite set of layers merges completely.

## Tail control permits taking the full moment

For \(ac\le Q\) either \(a\) or \(c\) is at most \(\sqrt Q\). With a projected slope fixed, fixing the small coordinate puts the other in one residue class modulo \(R\). This gives a maximum of \(O(\sqrt Q+(Q/R)\log Q)\) corners in a low-area atom, while the total low-area census is \(O(Q\log Q)\). Hence its count vector divided by \(Q\) tends to zero in \(\ell^\alpha\), by \(\|v\|_\alpha\le\|v\|_\infty^{1-1/\alpha}\|v\|_1^{1/\alpha}\).

For \(ac>Q\), fix \(g\) and a dyadic box \(x\asymp X,y\asymp Y\); put \(R'=\min(R,Q/g)\). For a given reported residue, the primitive fractions in the box agree modulo \(R'\). Distinct such fractions have nonzero determinant a multiple of \(R'\), so there are \(O(1+XY/R')\) per residue by their real slope separation. Each fraction contributes \(O(Q/(gXY))\) corners, since the line count is at most a constant times this value (admissibility gives \(xy<Q/(4g^2)\)). The whole box has \(O(Q/g)\) corners. Thus, with \(\beta=1-1/\alpha>0\), the box count vector divided by \(Q\) has norm at most
\[
 \frac{C}{g}\big((XY)^{-\beta}+(R')^{-\beta}\big).
\]
The first terms are summable over the dyadic \(g,X,Y\), with uniformly vanishing tails. There are \(O(\log^2 Q)\) boxes for each \(g\); the sum of the second terms is bounded by a constant times \((\log Q)^2(R^{-\beta}+Q^{-\beta})\), using \(\sum_g g^{\beta-1}<\infty\) over dyadic \(g\). Minkowski therefore reduces the answer to the fixed layers and fractions above. The odd coprime fraction sum is the Euler product \(\zeta_{\mathrm{odd}}(\alpha)^2/\zeta_{\mathrm{odd}}(2\alpha)\). This proves all the stated constants without assuming equidistribution of modular inverses.

## Replay

Direct positive-solution enumeration through \(Q=4096\) checks 128 bounded-fraction layer weights among 45,522 high-area corners, and reports four resolutions of the exact second-moment counts. The latter are finite diagnostics, not assumptions about their convergence.

```js
console.log((()=>{
const mod=(x,q)=>(x%q+q)%q;
function inv(x,q){if(q===1)return 0;let a=x,b=q,u=1,v=0;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}return a===1?mod(u,q):-1}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0,shells=0,out=[];
for(let h=8;h<=12;h++){
 const Q=2**h,S=new Int32Array(Q),P=new Map();
 for(let a=1;a<Q;a+=2)for(let c=1;c+a<=Q;c+=2){
  const ci=inv(c,a);if(ci<0)continue;
  const v=mod(Q*ci,a)||a,u=(Q-c*v)/a;
  if(u<1)continue;
  const r=mod(-c*inv(a,Q),Q);S[r]++;
  if(a*c<=Q)continue;
  const g=gcd(u,v),x=u/g,y=v/g;
  if(g&(g-1))throw Error("odd gcd");
  if(g<=4&&x<=5&&y<=5){
   const z=mod(x*inv(y,Q)-r,Q),A=Q/g;
   if(z%A||g>1&&(z/A)%2!==1||g===1&&z)throw Error("lift");
   const key=[g,x,y,r].join();P.set(key,(P.get(key)??0)+1);
  }
  cases++;
 }
 for(const [key,w] of P){
  const [g,x,y]=key.split(",").map(Number),target=Q/(g===1?2*x*y:g*g*x*y);
  if(Math.abs(w-target)>20)throw Error("bounded endpoint discrepancy");
  shells++;
 }
 const f=L=>{const R=Q/2**L,w=new Int32Array(R);for(let i=1;i<Q;i+=2)w[i%R]+=S[i];return w.reduce((s,z)=>s+(z/Q)**2,0)};
 out.push([h,f(0),f(1),f(2),f(Math.floor(h/2))]);
}
return {cases,shells,out};
})());
```
