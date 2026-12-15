# Two Petersen seams: 11 adaptive reads with two lies

For any two distinct seam coordinates of the five-label Petersen seam code, the exact worst-case adaptive cost under two false answers is **11**, when each of the 15 seams can be queried at most once. This improves [the exact fixed-bank cost 12](https://github.com/eliottcassidy2000/math/blob/392f3f1d54b04a97c3c9e3420c3a534db994818b/research/petersen-two-target-seams-exact-fixed-query-budget.md) by one. It is a finite computer-assisted result; it does not allow queries to be repeated.

## Certificate

Deduplicate the 1024 inputs to the 32 distinct codewords, as in the fixed-bank proof. Keep disjoint masks A,B,D of codewords at Hamming distance 0,1,2 from the transcript so far, on the path's queried coordinates. Stop successfully as soon as their union has only one value of the two target bits (an empty transcript fiber also imposes no condition). Otherwise, for a query a and answer y let P be the codewords with bit y at a. The exact successor is
```
(A∩P, (B∩P) ∪ (A\P), (D∩P) ∪ (B\P)).
```
A depth-h position is winning exactly when some unused query leaves winning positions for both answers at depth h−1. This recursion follows directly from the order of play and is exact, including for a malicious answerer. Successful children give an executable policy; exhaustive failure for all first-query choices gives the lower bound. Relabeling sends any first named seam to (01|23), so all other 14 choices suffice. The traversal below verifies loss at depth 10 and a win at 11 for every choice.

The appropriate contrast is against a worst-case fixed bank, not against typical wheel cost. Here the transcript chooses the next observation. This does not justify reconstructing an integral Frobenius packet from modular outputs.

## Replay (Node.js)
```js
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!pairs[i].some(x=>pairs[j].includes(x)))S.push(pairs[i].flatMap(a=>pairs[j].map(b=>pairs.findIndex(x=>x[0]===Math.min(a,b)&&x[1]===Math.max(a,b)))).reduce((v,k)=>v|1<<k,0));
function wt(a){a-=((a>>>1)&0x55555555);a=(a&0x33333333)+((a>>>2)&0x33333333);return (((a+(a>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
const codes=[...new Set(Array.from({length:1024},(_,x)=>S.reduce((y,s,j)=>y|((wt(x&s)&1)<<j),0)))], C=S.map((_,j)=>codes.reduce((m,w,i)=>m|(((w>>j)&1)<<i),0));
function solve(j,h){
 const L=Array.from({length:4},(_,y)=>(y&1?C[0]:~C[0])&(y&2?C[j]:~C[j])),M=new Map();
 function f(Q,A,B,D,h){
  const U=A|B|D;if(L.some(m=>(U&~m)===0))return true;if(!h)return false;
  const key=[Q,A,B,D,h].join(",");if(M.has(key))return M.get(key);
  let ok=false;
  for(let q=Q;q;q&=q-1){
   const b=q&-q,i=31-Math.clz32(b),P=C[i],N=~P;
   if(f(Q^b,A&N,(B&N)|(A&P),(D&N)|(B&P),h-1)&&f(Q^b,A&P,(B&P)|(A&N),(D&P)|(B&N),h-1)){ok=true;break;}
  }
  M.set(key,ok);return ok;
 }
 return [f(32767,-1,0,0,h),M.size];
}
for(let j=1;j<15;j++){
 const a=solve(j,10),b=solve(j,11);
 if(a[0]||!b[0])throw Error("unexpected result at "+j);
 console.log(j,wt(S[0]&S[j]),a,b);
}
```
