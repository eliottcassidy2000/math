# An exact likelihood and sampler for every finite Pascal read

This extends [the endpoint/core seam](https://github.com/eliottcassidy2000/math/commit/a3f99a15ab76682229d93fd8721167957c7ea088) and [the biased pulse boundary law](https://github.com/eliottcassidy2000/math/commit/dfda4a6aa96950b5d7319ddce5e4db0aa72b4541). No length restriction, uniform bias, or near-dyadic assumption is needed. For independent binary input bits of arbitrary respective probabilities \(p_0,\ldots,p_{n-1}\), any single output \(y\) of the rectangular Pascal operator \(D^t=(I+S)^t\) has an exact likelihood recursion using \(O(n\log n)\) elementary operations, and \(O(n)\) when \(y=0\). The same recursion is an exact posterior sampler. For the Gilbreath interpretation these are *post-contraction* maximum marks, not raw prime gaps.

## Two branches, one surviving problem

Let \(L(p,t,y)=\Pr(D^tX=y)\), with \(y\) of length \(n-t\). Handle \(t=0\) by a product of the individual probabilities and \(t=n\) by \(L=1\). Otherwise take the greatest power of two \(P<n\), and put \(c=n-P\) (so \(1\le c\le P\)). Since \(D^P=I+S^P\), it reads the matching
\[
E_i=X_i\oplus X_{P+i}, \qquad 0\le i<c.
\]
These pairs are disjoint. They have probabilities \(r_i(e)=\Pr(E_i=e)\); for example \(r_i(1)=p_i+p_{P+i}-2p_ip_{P+i}\).

* **If \(t\ge P\)**, discard the unmatched registers. The read is \(D^{t-P}E\), and \(E\) is independent, so \(L(p,t,y)=L(r(1),t-P,y)\).
* **If \(t<P\)**, compute \(e=D^{P-t}y\), a word of length \(c\). Conditioning on this matching event contributes \(\prod_i r_i(e_i)\) and leaves the first \(P\) registers independent. For \(i<c\), their new probabilities are \(p'_i=p_i\Pr(X_{P+i}=1\oplus e_i)/r_i(e_i)\); for other indices they are unchanged. A zero denominator means likelihood zero. Now recurse on \(L(p',t,y_{[0,P-t)})\), multiplied by the conditioning product.

The second branch does not discard any constraint. The prefix of length \(P-t\) of any output is \(D^t\) on the first \(P\) input bits. Together with \(e\) it determines the complete output: the final coefficient in each row of \(D^{P-t}\) is 1, so each successive equation solves for the next output bit. This triangular inverse is exactly the gluing at the seam. Conversely any realization satisfying the matching and that prefix has the prescribed output.

In the second branch \(n'\) can be \(n-1\) when \(n=P+1\), but the following step halves that power-of-two input. Thus the sum of input lengths along the recursion is \(O(n)\). Use the binary digits of \(P-t\) to apply \(D^{P-t}\) via maps \(I+S^{2^j}\) for its active bits, giving \(O(n\log n)\) overall; for the all-zero read the seam word is identically zero and no transformation is necessary. This counts arithmetic operations, not the bit cost of exact rational probabilities. It is not a claim about listing all output probabilities in that time.

## Exact posterior sampling

In the first branch recursively sample the paired XOR vector conditioned on the reduced output. Given it, independently sample each left endpoint from its two-point conditional law and recover its mate by XOR; untouched input bits retain their independent priors. In the second branch recursively sample the first \(P\) input bits under the shortened output and modified priors; reconstruct the remaining \(c\) bits from the seam equations. This yields an exact posterior draw including at the zero word, with no rejection sampling. The paired coordinates may originally have different or deterministic priors.

## Archive cues and checks

- [Mahler/Lee–Yang tournament polynomials](https://github.com/eliottcassidy2000/math/commit/4032cec5365dbb5edd89be854f4da72b2983081d) suggested factoring an observable before aggregating its coefficients; the operative factor here is \(D^P=I+S^P\).
- [The sparse elimination fill-in audit](https://github.com/eliottcassidy2000/math/commit/0879ec0fc2e36928f7f9558a0797d401dd04afed) suggested checking that a discarded observation genuinely follows from retained pivots. Here monicity reconstructs every discarded output bit.
- [Pell-orbit lift filters](https://github.com/eliottcassidy2000/math/commit/80847f43e572d41a5452464ac76a22773f0bc9f2) suggested retaining a separate lift condition when reducing the main object; here that condition is a matching parity vector and gives an explicit likelihood factor.

Replay: 12,246 output probabilities compared with literal enumeration for all input lengths up to 10, all depths, and three prior profiles including deterministic coordinates.

```js
function diff(x,t){
 x=x.slice();
 for(let d=1;t;d*=2,t>>=1)if(t&1){
  for(let i=0;i+d<x.length;i++)x[i]^=x[i+d];
  x.length-=d;
 }
 return x;
}
function lik(p,t,y){
 const n=p.length;
 if(t===n)return 1;
 if(t===0)return p.reduce((z,a,j)=>z*(y[j]?a:1-a),1);
 const P=2**Math.floor(Math.log2(n-1)),c=n-P;
 if(t>=P)return lik(p.slice(0,c).map((a,i)=>a+p[i+P]-2*a*p[i+P]),t-P,y);
 const e=diff(y,P-t), b=p.slice(0,P);let Q=1;
 for(let i=0;i<c;i++){
  const u=p[i+P],one=p[i]*(e[i]?1-u:u),zero=(1-p[i])*(e[i]?u:1-u);
  if(one+zero===0)return 0;
  b[i]=one/(one+zero);Q*=one+zero;
 }
 return Q*lik(b,t,y.slice(0,P-t));
}
const arr=(n,m)=>Array.from({length:n},(_,j)=>(m>>j)&1);
const idx=a=>a.reduce((s,a,j)=>s+(a<<j),0);
let cells=0;
for(let n=1;n<=10;n++)for(let t=0;t<=n;t++)for(let mode=0;mode<3;mode++){
 const p=Array.from({length:n},(_,j)=>mode===0?.2:mode===1?((j*7+3)%13)/13:((j*3+2)%7)/6);
 const mass=new Float64Array(1<<(n-t));
 for(let m=0;m<(1<<n);m++){
  const x=arr(n,m);
  mass[idx(diff(x,t))]+=p.reduce((w,a,j)=>w*(x[j]?a:1-a),1);
 }
 for(let i=0;i<mass.length;i++){
  if(Math.abs(mass[i]-lik(p,t,arr(n-t,i)))>2e-12)throw Error([n,t,mode,i]);
  cells++;
 }
}
return cells;
```
