# Three-lie width-64 adaptive Lucas lookup: 19–20 reads

The adaptive literal membership bank for width 64, with repeats, can correct **three** silent errors in **20** reads and cannot do so in **18**. The exact budget is therefore 19 or 20. This advances the [exact two-lie budget](riemann-gilbreath-lucas-adaptive-two-lie-exact.md), and the [fixed laminar formula](riemann-gilbreath-laminar-fixed-fault-budgets.md) gives 657 reads for the same three lies. Every announced erasure adds exactly one attempt to either adaptive bound. This is a finite local lookup, not a wall-height result.

Keep four sets of live candidates according to their numbers of spent lies. The executable recursion checks exactly the actual Lucas query family, pruning only with the necessary transcript count and merging cuts that agree on the live states up to complement. It explores 1,736 nontrivial states to rule out depth 18 and 5,924 to construct a depth-20 strategy. Depth 19 is unresolved here.

```js
function sig(s,j){
 let a=new Set();
 for(let k=0;k<j+s;k++){
  let w=0n;
  for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===k-i)w|=1n<<BigInt(i);
  if(w)a.add(w);
 }
 return a;
}
const T=new Map();
for(let j=0;j<128;j++){
 const a=sig(64,j);T.set([...a].map(String).sort().join(","),a);
}
const U=[...T.values()],Q=new Map(),root=(1n<<BigInt(U.length))-1n;
for(let i=0;i<U.length;i++)for(const w of U[i])Q.set(w,(Q.get(w)||0n)|(1n<<BigInt(i)));
const qs=[...new Set(Q.values())].map(a=>[a,root^a]);
function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
function run(d,E){
 const states=new Map(); let visits=0;
 const V=(n,e)=>{let s=1,t=1;for(let i=1;i<=Math.min(n,e);i++){t=t*(n+1-i)/i;s+=t;}return s;};
 const F=Array.from({length:d+1},(_,n)=>Array.from({length:E+1},(_,e)=>V(n,E-e)));
 function go(A,r){
  const all=A.reduce((a,b)=>a|b,0n);
  if(!(all&(all-1n)))return true;
  if(!r||A.reduce((v,a,k)=>v+pop(a)*F[r][k],0)>2**r)return false;
  const key=[r,...A].join(":"); if(states.has(key))return states.get(key);
  visits++;
  const seen=new Set(),C=[];
  for(const [q,c] of qs){
   if(seen.has(q&all))continue;seen.add(q&all);seen.add(c&all);
   const a=A.map((x,i)=>(x&q)|((A[i-1]||0n)&c)), b=A.map((x,i)=>(x&c)|((A[i-1]||0n)&q));
   const wa=a.reduce((v,x,i)=>v+pop(x)*F[r-1][i],0),wb=b.reduce((v,x,i)=>v+pop(x)*F[r-1][i],0);
   if(Math.max(wa,wb)<=2**(r-1))C.push([Math.max(wa,wb),...(wa>=wb?[a,b]:[b,a])]);
  }
  C.sort((a,b)=>a[0]-b[0]);
  for(const [_,a,b] of C)if(go(a,r-1)&&go(b,r-1)){states.set(key,true);return true;}
  states.set(key,false);return false;
 } 
 return {d,E,ok:go([root,...Array(E).fill(0n)],d),visits};
}
const a=run(18,3),b=run(20,3);
if(a.ok||!b.ok)throw Error("budget");
console.log(a,b);
```
