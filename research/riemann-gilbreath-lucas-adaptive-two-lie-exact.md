# Sixteen adaptive Lucas membership reads correct two lies

For the width-64 local Lucas table, with 121 candidates, the optimal adaptive literal-query budget with repeats is **16** for two adversarial lies, or **16+s** for two lies and s announced erasures. The corresponding fixed budget with no erasures is [478](riemann-gilbreath-laminar-fixed-fault-budgets.md). The sphere bound only forces 14. This concerns local table recovery, not the prime triangle.

The exact search extends the [one-lie recursion](riemann-gilbreath-lucas-one-lie-adaptive-twelve.md). Track disjoint sets A_i of candidates disagreeing with exactly i previous answers. A reply moves each inconsistent member up one level, dropping it if it has exhausted its budget. With r queries remaining, its transcript weight for a candidate in A_i is the sum of binom(r,j) over j≤e−i; total weight above 2^r is a necessary impossibility test. Below that bound check every distinct literal cut on the live candidates up to complement. The recurrence is exact because each feasible cut must win in both subtrees and the masks account for every error location. At two lies the replay visits 4, 1,277 and 2,149 nontrivial states at depths 14, 15 and 16, respectively; only 16 succeeds. At depth 18 the same replay also rules out three lies, without claiming that budget is closed.

For s erasures, re-ask the erased query and ignore the erasure; the lower bound is obtained by erasing the first s attempts and then playing the lie game. Thus the adaptive cost rises by exactly s.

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
const a=run(14,2), b=run(15,2), c=run(16,2), d=run(18,3);
if(a.ok||b.ok||!c.ok||d.ok)throw Error("budget");
console.log([a,b,c,d]);
```
