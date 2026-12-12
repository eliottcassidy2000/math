# Cross-ratio and pole compute the entire Paley four-cut deck

The [elliptic quartet correction](https://github.com/eliottcassidy2000/math/commit/7a5cbe5e3d658d64f04cbf11be17d63048acb1c3) is exact, but a direct inventory scans binom(q,4) quartets and does q work per quartet. It is enough to carry two marked field elements: the cross-ratio lambda and the pole h of the affine chart. The exact unlabeled joint histogram of cyclic-triangle counts c and Frobenius traces A over Paley quartets can be formed in O(q²) field operations (plus integer histogram bookkeeping).

Let q≡3 mod 4 be a prime power. For lambda outside {0,1}, put f_lambda(x)=x(x−1)(x−lambda) and let a_lambda=−sum_x chi(f_lambda(x)), the trace of its Legendre curve. For h outside {0,1,lambda}, define the four locations
```
Q(lambda,h) = {0, 1/(0−h), 1/(1−h), 1/(lambda−h)}.
```
Read their directed triangles in the Paley orientation and set A(lambda,h)=chi(f_lambda(h)) a_lambda. Then each pair (lambda,h) contributes q(q−1)/24 to the joint histogram of unordered quartets at the entry (c(Q(lambda,h)), A(lambda,h)); rational contributions may be aggregated by multiplying all entries by 24 first. Consequently the centered four-cut six-cycle histogram follows by applying V=(2q−22)c+3+3A and centering. One trace sum per lambda and constant work per (lambda,h) suffice. The same labels also compose across odd finite-field extensions: the pole and cross-ratio are unchanged, the quadratic twist sign is unchanged, and the two Frobenius eigenvalues for a_lambda are raised to the extension degree. This is not transport between different characteristics.

## Why the pole controls the twist

Given an ordered quartet of finite distinct points, the unique projectivity carrying (infinity,0,1) to its first three entries sends exactly one lambda to its fourth. The inverse image of infinity is a finite h outside {0,1,lambda}. For fixed lambda,h all such projectivities differ from g_h(x)=1/(x−h) by postcomposition with an affine map. There are exactly q(q−1) such affine maps. They either preserve every Paley arc or reverse them all, so leave c unchanged. On the monic quartic they scale the right-hand side by a fourth power under the coordinate change, leaving its trace unchanged. Forgetting the ordering divides the total count by 24.

Multiplying the four factors shows
```
product_(a in Q(lambda,h)) (g_h(x)−a)
 = f_lambda(x) / [ f_lambda(h) (x−h)^4 ] .
```
Hence the smooth quartic is the quadratic twist of the Legendre curve by 1/f_lambda(h), and its trace is the stated A. The cross-ratio alone cannot determine it: the pole keeps the twist needed to preserve the monic quartic's two rational infinities. In particular this is a literal discrete instance where changing charts preserves the underlying geometric curve but changes the arithmetic return.

## Exact moment transfer

For fixed lambda, the twist sign over the q−3 allowed poles has sum −a_lambda. Thus selecting a uniform unordered quartet gives exactly
```
E_Q phi(A) =
 [sum_lambda ((q−3−a_lambda)phi(a_lambda)
             +(q−3+a_lambda)phi(−a_lambda))] / [2(q−2)(q−3)].
```
Every even moment is the same as the Legendre-family moment. Every odd moment is minus the **next even** Legendre-family moment divided by q−3. In particular
```
E A = −(q+1)/(q−2),
E T = 3/(q−2), where T=−1−A.
```
To get this explicitly, put w(x)=chi(x(x−1)); its sum is −1 and the sum of its squares is q−2. The correlation sum over all lambda of chi(x−lambda)chi(y−lambda) is q−1 on the diagonal and −1 off it. Thus the sum of the trace squares over all lambda is q(q−2)−1; removing the two singular parameters subtracts 2. This gives (q+1)(q−3) and the stated mean. For the full switch deck one must retain c jointly with A; multiplying separate histograms is not this formula.

## Literal check

The following directly enumerates 2,539,577 quartets across ten prime orders and independently matches their whole joint histograms to 17,260 cross-ratio/pole addresses. It also verifies the mean and the cubic/fourth moment transfer.

```js
function replay(){
let cards=0,addresses=0,out=[];
for(const q of [7,11,19,23,31,43,47,59,67,71]){
 const V=Array.from({length:q},(_,i)=>i),m=x=>(x%q+q)%q,R=new Set(V.slice(1).map(x=>m(x*x)));
 const chi=x=>x===0?0:R.has(x)?1:-1;
 const inv=V.map(x=>V.find(y=>m(x*y)===1));
 const S=V.map(x=>V.map(y=>chi(m(y-x))));
 const c=([a,b,c,d])=>[[a,b,c],[a,b,d],[a,c,d],[b,c,d]].reduce((z,[x,y,w])=>z+ +(S[x][y]===S[y][w]&&S[y][w]===S[w][x]),0);
 const t=Q=>V.reduce((z,x)=>z+Q.reduce((a,i)=>a*S[x][i],1),0);
 const hist=new Map(), fast=new Map(),push=(M,k,v)=>M.set(k,(M.get(k)||0)+v);
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let z=b+1;z<q;z++)for(let d=z+1;d<q;d++){
  const X=[a,b,z,d];push(hist,c(X)+":"+(-1-t(X)),24);cards++;
 }
 let leg2=0, leg4=0, m1=0, m3=0;
 for(let l=2;l<q;l++){
  const f=x=>m(x*(x-1)*(x-l));
  const a=-V.reduce((z,x)=>z+chi(f(x)),0);
  leg2+=a**2;leg4+=a**4;
  for(const h of V){
   if(h===0||h===1||h===l)continue;
   const X=[0,...[0,1,l].map(x=>inv[m(x-h)])], A=chi(f(h))*a;
   if(-1-t(X)!==A)throw Error("trace");
   push(fast,c(X)+":"+A,q*(q-1));m1+=A;m3+=A**3;addresses++;
  }
 }
 if(hist.size!==fast.size||[...hist].some(([k,v])=>fast.get(k)!==v))throw Error("histogram");
 if(leg2!==q*q-2*q-3||m1!==-leg2||m3!==-leg4)throw Error("moment");
 out.push({q,types:hist.size,leg2,leg4});
}
return {cards,addresses,out};}
console.log(replay());
```
