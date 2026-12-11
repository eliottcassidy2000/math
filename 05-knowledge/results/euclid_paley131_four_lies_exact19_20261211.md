# Paley(131) needs exactly nineteen adaptive probes with four lies

This closes the 19-versus-20 gap in [Gauss's four-lie census](https://github.com/eliottcassidy2000/math/commit/ef3b26864d8dd33e17549765a8b2c5764bea2031). Model: 66 squared addresses over F_131, nonzero squared offsets, adversarial erasure signs free of charge, and at most four paid flips. Eighteen binary queries cannot work because 66·Σ_(j≤4) binom(18,j)=267,168>262,144. The ordinary sphere bound suffices for the lower bound at this prime.

The exact search below finds a depth-19 tree starting at offset 1. Independent traversal of the retained policy checks **97,713 distinct internal states** (the same state and remaining depth can occur on multiple branches). The search expanded 559,514 memo states, of which 271,858 were ruled out. The traversal does not rerun the query ordering or assume heuristic success. It follows both signs and requires each terminal candidate union to have at most one member.

A state keeps disjoint address banks indexed by minimum paid flips. Erasures survive both replies at no cost. For a nonerased wrong sign the address moves one bank up and is discarded past four. Reject a successor whose sphere weight exceeds the remaining binary leaves. Queries having only one nonerased live sign can be skipped: the adversary can answer that sign, leaving the entire state unchanged. Candidate probes are ordered by their heavier successor's weight and then by combined weight. This is an adaptive certificate, not a fixed bank.

## Exact replay (Node.js)

```js
function solve(p,H,L,limit){
 const n=(p+1)>>1,C=Array(p).fill(-1);C[0]=0;for(let j=1;j<n;j++)C[j*j%p]=1;
 const B=Array.from({length:n-1},(_,j)=>{const t=j+1;let P=0n,M=0n,Z=0n;for(let a=0;a<n;a++){const z=C[(t*t-a*a+p*p)%p],b=1n<<BigInt(a);
  if(z>0)P|=b;else if(z<0)M|=b;else Z|=b;}return {t,P,M,Z};});
 const pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const w=Array.from({length:H+1},()=>new Int32Array(L+1));
 for(let d=0;d<=H;d++)for(let j=L;j>=0;j--)w[d][j]=d===0?1:w[d-1][j]+(j<L?w[d-1][j+1]:0);
 const weight=(S,d)=>S.reduce((s,x,i)=>s+w[d][i]*pop(x),0),choice=new Map(),fail=new Set();
 const all=S=>S.reduce((x,y)=>x|y,0n), single=x=>(x&(x-1n))===0n;
 const move=(S,I,J,Z)=>S.map((s,i)=>(s&(I|Z))|(i?S[i-1]&J:0n));
 let calls=0;
 function rec(S,d){
  const a=all(S);if(single(a))return true;
  if(!d||weight(S,d)>2**d)return false;
  const key=d+"|"+S.join();if(fail.has(key))return false;if(choice.has(key))return true;
  if(++calls>limit)throw Error([calls,d]);
  let options=[];
  for(const {t,P,M,Z} of B){
   if(!((P&a)&&(M&a)))continue;
   const X=move(S,P,M,Z),x=weight(X,d-1);if(x>2**(d-1))continue;
   const Y=move(S,M,P,Z),y=weight(Y,d-1);if(y>2**(d-1))continue;
   options.push([Math.max(x,y),x+y,t,X,Y,x,y]);
  }
  options.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
  for(const [,,t,X,Y,x,y] of options)if((x>=y?rec(X,d-1)&&rec(Y,d-1):rec(Y,d-1)&&rec(X,d-1))){choice.set(key,t);return true;}
  fail.add(key);return false;
 }
 const initial=[(1n<<BigInt(n))-1n,...Array(L).fill(0n)];
 let good;try{good=rec(initial,H);}catch(e){return {error:String(e),calls,fail:fail.size};}
 const seen=new Set(),front=[{S:initial,d:H}];for(let j=0;good&&j<front.length;j++){
  const {S,d}=front[j],a=all(S);if(single(a))continue;const key=d+"|"+S.join();
  if(seen.has(key))continue;seen.add(key);const t=choice.get(key);if(!t||d===0)throw Error("certificate");
  const {P,M,Z}=B[t-1];front.push({S:move(S,P,M,Z),d:d-1},{S:move(S,M,P,Z),d:d-1});
 }
 return {p,H,L,good,calls,fail:fail.size,cert:seen.size,choice:choice.get(H+"|"+initial.join())};
}
const r=solve(131,19,4,1000000);
if(!r.good||r.cert!==97713||r.choice!==1)throw Error(JSON.stringify(r));
console.log(r);
```
