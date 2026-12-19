# Complete 105-wheel period census for depth-three shift-three chains

For the [depth-three chain with the terminal prime retained](https://github.com/eliottcassidy2000/math/blob/4f7cf8096a6cbac809a880e1e04078a57b45a868/research/gilbreath-shift-three-mod105-two-certified-phases.md), the exact min-plus register has a repeated normalized vector in **every** threshold class mod 105. The rise is 105 in 102 classes. The three exceptions are:

| B mod 105 | Period in seams | Rise | Preperiod |
|--:|--:|--:|--:|
|21|83|210|12|
|51|85|210|9|
|80|97|210|9|

The lowest asymptotic mark slope is **83/210**, occurring only in class 21. The highest is **58/105**, in classes 8, 23 and 68. The replay returns the exact count at each B≥104, not just slopes. For instance the prior two ceilings 430 and 488 are reproduced at 1000 and 1001. These are upper bounds for actual prime starts above 7 and sharp only on the 3–5–7 wheel. A repeated full register certifies the future; no extrapolation from a repeated scalar minimum is used.

## Two cyclic distance transforms

Use the earlier state (a,p) with current anchor residue a and prime residue p. For wheel modulus M=105, let t=2a+B and y=t−x modulo M. Then the intermediate prime residue is p+2y, and the arrival is q=p+2(3(y−a)+z). For fixed y,p,a,q the cheapest z is the centered representative of (q−p)/2−3(y−a). Among y with p+2y a unit, minimize this absolute value plus (t−y mod M)+1. A forward circular scan of the function of y, charging one per step, computes that cost c for every threshold residue t in one pass after one warm-up circuit. This shares transition preparation across all 105 thresholds.

Given c and q, the transition to next anchor residue a' has weight c+(a−c−a' mod M). The same circular one-per-step transform sends the vector of arrival-anchor costs at q to the least cost as a function of a−c. Missing anchors get infinity. Thus the whole optimized recurrence is the original recurrence, with residues and terminal condition unchanged. The replay checks all 15 residue classes of the smaller wheel against the direct implementation and reproduces both published 105-wheel cases.

Here is the table, indexed by B mod 105, of [preperiod, period, rise]:
```text
[[11,44,105],[9,53,105],[23,53,105],[20,45,105],[12,49,105],[56,51,105],[35,42,105],[12,49,105],[32,58,105],[47,46,105],[34,45,105],[45,53,105],[14,48,105],[17,54,105],[27,52,105],[44,43,105],[35,51,105],[10,52,105],[51,46,105],[6,50,105],[21,50,105],[12,83,210],[20,50,105],[17,58,105],[7,45,105],[16,45,105],[37,51,105],[14,47,105],[8,53,105],[19,52,105],[29,44,105],[14,50,105],[13,52,105],[10,46,105],[18,50,105],[15,51,105],[17,42,105],[24,49,105],[18,55,105],[22,45,105],[41,47,105],[19,52,105],[23,46,105],[16,57,105],[52,52,105],[8,42,105],[11,51,105],[30,54,105],[17,45,105],[19,50,105],[54,49,105],[9,85,210],[31,50,105],[13,55,105],[15,48,105],[31,45,105],[22,51,105],[16,47,105],[39,54,105],[59,50,105],[17,44,105],[14,50,105],[35,52,105],[53,45,105],[8,51,105],[17,50,105],[29,42,105],[54,49,105],[34,58,105],[22,48,105],[33,45,105],[27,53,105],[22,45,105],[18,51,105],[10,52,105],[32,45,105],[18,52,105],[40,53,105],[20,45,105],[19,50,105],[9,97,210],[21,43,105],[21,51,105],[33,56,105],[15,47,105],[53,44,105],[34,51,105],[23,46,105],[13,53,105],[41,52,105],[5,43,105],[17,50,105],[45,52,105],[12,45,105],[25,48,105],[26,50,105],[35,44,105],[25,49,105],[33,55,105],[21,46,105],[42,45,105],[15,50,105],[14,46,105],[16,55,105],[30,53,105]]
```

## Replay (JavaScript)

```js
function sweep(M,K=260){
 const md=x=>(x%M+M)%M, gcd=(a,b)=>b?gcd(b,a%b):a;
 const U=Array.from({length:M},(_,x)=>x).filter(x=>gcd(x,M)===1), I=U.length;
 const S=U.flatMap((p,i)=>Array.from({length:M},(_,a)=>a).filter(a=>gcd(md(p+2*a),M)===1).map(a=>[a,p,i]));
 const J=S.length, inf=1000000, inv=(M+1)>>1;
 // T[(a,p),q,t] minimizes cyclic waiting in x and centered distance in z.
 const T=new Uint16Array(J*I*M);
 for(let j=0;j<J;j++){
  const [a,p]=S[j];
  for(let qi=0;qi<I;qi++){
   const b=(j*I+qi)*M, q=U[qi];let v=inf;
   for(let yy=0;yy<2*M;yy++){
    const y=yy%M;v++;
    if(gcd(md(p+2*y),M)===1){const z=md(inv*(q-p)-3*(y-a));v=Math.min(v,Math.min(z,M-z));}
    if(yy>=M)T[b+y]=v+1;
   }
  }
 }
 const out=[];
 for(let B=0;B<M;B++){
  let D=Int32Array.from(S,([a])=>a||M);const seen=new Map(),mins=[];
  const idx=new Uint16Array(J*I), offset=new Uint16Array(J*I);
  for(let j=0;j<J;j++){
   const [a]=S[j], t=md(2*a+B);
   for(let qi=0;qi<I;qi++){
    const b=j*I+qi,c=T[b*M+t];idx[b]=qi*M+md(a-c);offset[b]=c;
   }
  }
  const H=new Int32Array(I*M);
  for(let step=0;step<=K;step++){
    let m=Math.min(...D),key=D.map(x=>x-m).join(",");
    if(seen.has(key)){let pre=seen.get(key);out.push([pre,step-pre,m-mins[pre],mins]);break;}
    seen.set(key,step);mins.push(m);
    H.fill(inf);for(let j=0;j<J;j++)H[S[j][2]*M+S[j][0]]=D[j];
    for(let qi=0;qi<I;qi++){const b=qi*M;let v=inf;for(let pp=0;pp<2*M;pp++){const k=b+pp%M;v=Math.min(v+1,H[k]);if(pp>=M)H[k]=v;}}
    const F=new Int32Array(J);
    for(let j=0;j<J;j++){let v=inf;const b=j*I;for(let qi=0;qi<I;qi++)v=Math.min(v,offset[b+qi]+H[idx[b+qi]]);F[j]=v;}
    D=F;
  }
  if(out.length!==B+1)throw Error('repeat '+B);
 }
 return out;
}
function marks([j,p,r,min],B){
 let m=0;for(let i=0;i<min.length;i++)if(min[i]<=B)m=Math.max(m,i+1+(i>=j?p*Math.floor((B-min[i])/r):0));return m;
}
const A=sweep(105);
const expected=[[11,44,105],[9,53,105],[23,53,105],[20,45,105],[12,49,105],[56,51,105],[35,42,105],[12,49,105],[32,58,105],[47,46,105],[34,45,105],[45,53,105],[14,48,105],[17,54,105],[27,52,105],[44,43,105],[35,51,105],[10,52,105],[51,46,105],[6,50,105],[21,50,105],[12,83,210],[20,50,105],[17,58,105],[7,45,105],[16,45,105],[37,51,105],[14,47,105],[8,53,105],[19,52,105],[29,44,105],[14,50,105],[13,52,105],[10,46,105],[18,50,105],[15,51,105],[17,42,105],[24,49,105],[18,55,105],[22,45,105],[41,47,105],[19,52,105],[23,46,105],[16,57,105],[52,52,105],[8,42,105],[11,51,105],[30,54,105],[17,45,105],[19,50,105],[54,49,105],[9,85,210],[31,50,105],[13,55,105],[15,48,105],[31,45,105],[22,51,105],[16,47,105],[39,54,105],[59,50,105],[17,44,105],[14,50,105],[35,52,105],[53,45,105],[8,51,105],[17,50,105],[29,42,105],[54,49,105],[34,58,105],[22,48,105],[33,45,105],[27,53,105],[22,45,105],[18,51,105],[10,52,105],[32,45,105],[18,52,105],[40,53,105],[20,45,105],[19,50,105],[9,97,210],[21,43,105],[21,51,105],[33,56,105],[15,47,105],[53,44,105],[34,51,105],[23,46,105],[13,53,105],[41,52,105],[5,43,105],[17,50,105],[45,52,105],[12,45,105],[25,48,105],[26,50,105],[35,44,105],[25,49,105],[33,55,105],[21,46,105],[42,45,105],[15,50,105],[14,46,105],[16,55,105],[30,53,105]];
if(JSON.stringify(A.map(x=>x.slice(0,3)))!==JSON.stringify(expected))throw Error("periods");
if(marks(A[55],1000)!==430||marks(A[56],1001)!==488)throw Error("baseline");
```
