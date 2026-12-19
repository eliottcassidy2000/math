# Rule 126 crossing and panel triples have one-sided optimal column transport

At width \(2^k\), compare the two equally numerous marked families: cross-reset triples and ordered within-panel triples. Charge a unit of work for each unit of column distance traveled by a triple. This is different from the [number of triples that must change columns](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md), which charges any move once.

Let \(C_k\) count either family, so \(C_0=1,C_1=3,C_{k+2}=3C_{k+1}+2C_k\). The minimum total distance \(R_k\) has generating function
\[
  \sum_{k\ge0}R_k z^k=\frac{2z^2}{(1-z^2)(1-6z-8z^2)}.
\]
It starts \(0,0,2,12,90,636,4538,\ldots\). In units of full panel widths, the average distance tends to
\[
 \frac{R_k}{2^k C_k}\longrightarrow
 \frac{2}{4\rho^2-1}=0.0402101917\ldots,\qquad \rho=\frac{3+\sqrt{17}}2.
\]
There is a minimizing bijection that moves no crossing triple to the left. In fact every distance-minimizing bijection is one-sided, since any leftward movement would increase the total above the signed displacement lower bound.

## Why the cumulative difference never changes sign

Let \(D_k(s)\) be crossing count minus panel count in column \(s\). Use the exact sign bands in the cited work. The lower half (most significant bit 0) is nonnegative pointwise. In the upper half, the signed load with most significant prefix 11 is the upper half of the preceding level, by deletion of one leading 1. Between these pieces, the band 10 consists of a nonpositive segment (prefixes 1000, 1001, 1010) and a nonnegative segment (1011). The total of the last positive segment is \(2C_{k-4}\) for \(k\ge4\). The cumulative difference just before prefix 11 is \(2C_{k-3}\): the total over the entire level is zero and the upper half of the preceding level has net \(-2C_{k-3}\) by the midpoint identity. Thus the minimum inside 10 is at least \(2C_{k-3}-2C_{k-4}\ge0\). The cumulative difference inside 11 agrees with that at the corresponding cut of the preceding upper half, since its starting value agrees with the preceding midpoint. Direct verification at widths through eight starts the induction.

Order the triples in each family by their column, with arbitrary tie-breaking. Nonnegative cumulative differences imply the corresponding target column is never smaller than the source column. This bijection attains the absolute-displacement lower bound \(\sum_s s\,(\text{panel}_s-\text{cross}_s)\) and hence is distance-optimal.

## Exact moment certificate

Use the cited 17-state automaton and its terminal difference \(v=\text{panel}-\text{cross}\). Let \(T_0,T_1\) denote the two observed-bit operators and \(T=T_0+T_1\). Start \(v_0=v,M_0=0\). The two-vector recurrence
\[
 v_{k+1}=T v_k,\qquad M_{k+1}=2T M_k+T_1 v_k
\]
reads the first moment at the initial state: prepending the low bit maps a column \(s\) to \(2s+b\). The equation
\[
 R_{k+4}-6R_{k+3}-9R_{k+2}+6R_{k+1}+8R_k=0
\]
is checked at 34 consecutive indices by the exact code below. The residual sequence is an observation of the same 34-dimensional two-vector operator, so Cayley–Hamilton propagates those zeros to every index. The four initial values give the displayed generating function. Equivalently \(R_k=2\sum_{j\ge0,\ k-2-2j\ge0}2^{k-2-2j}C_{k-2-2j}\); the limiting ratio follows from the two roots of the recurrence for \(C_k\).

This counts minimum geometric movement for the public fixed Rule 126 orbit. It does not claim that the reversible colored-strip bijection realizes this minimum, nor that the Rule 30 center satisfies an analogous law.

```js
const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});

const d=panel.map((v,i)=>v-cross[i]);
const T=(v,b)=>E.map(r=>r.reduce((z,[x,j])=>z+(b===undefined||b===x?v[j]:0n),0n));
let v=d,W=d.map(()=>0n),A=[];
for(let i=0;i<38;i++){A.push(W[0]);const b=T(v,1);W=T(W).map((x,j)=>2n*x+b[j]);v=T(v);}
if(String(A.slice(0,4))!=="0,0,2,12")throw Error("initial");
for(let k=0;k<34;k++)if(A[k+4]-6n*A[k+3]-9n*A[k+2]+6n*A[k+1]+8n*A[k])throw Error("recurrence");
let L=[d];
for(let k=0;k<=13;k++){
 let s=0n,cost=0n;
 for(const q of L){s-=q[0];if(s<0n)throw Error("prefix");cost+=s;}
 if(s||cost!==A[k])throw Error("transport");
 L=L.flatMap(r=>[T(r,0),T(r,1)]);
}
console.log(A.slice(0,10).map(String));
```
