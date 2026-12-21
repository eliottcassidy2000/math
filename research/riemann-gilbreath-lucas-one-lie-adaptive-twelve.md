# Twelve adaptive literal Lucas reads correct one lie at width 64

At width 64 there are 121 local charge tables. In the literal membership model with rereads, a single adversarial wrong answer requires **exactly 12 adaptive queries**, versus [299 fixed](riemann-gilbreath-laminar-fixed-fault-budgets.md). The unrestricted transcript bound gives only 11; it is not attained by the actual Lucas query family. This recovers a local table, not a prime gap.

## Exact decision recursion

At a node let A be tables consistent with every answer so far and B tables consistent after exactly one lie. For a literal yes-set Q, the two children are
```
yes: (A∩Q, (B∩Q)∪(A\Q))
no:  (A\Q, (B\Q)∪(A∩Q)).
```
A state with at most one remaining table succeeds. With r questions left, (r+1)|A|+|B|≤2^r is necessary: each unused-lie candidate gives r+1 distinct remaining transcripts, while a spent-lie candidate gives one. A successful branch that stops early can be extended to depth r without changing its output, so the bound still holds there. A recursion checks all actual yes-sets, merged when they agree on A∪B up to complement. Such a merge only swaps the two child states. Dropping an empty or universal yes-set on the whole table family cannot hurt: its answer cannot identify a table, and ignoring that query only makes a possible lie remain available, which is already part of the adversary's budget. Alternatively take it as available in the recursion; the outcomes are unchanged.

The replay checks 11 and 12 directly. It uses only nonnegative integer transcript counts and exact bit sets. No search timeout is used.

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
function solve(depth){
 const memo=new Map();
 function go(A,B,r){
  const all=A|B;
  if(!(all&(all-1n)))return true;
  if(r===0||(r+1)*pop(A)+pop(B)>2**r)return false;
  const key=[r,A,B].join(":");
  if(memo.has(key))return memo.get(key);
  const seen=new Set(),choices=[];
  for(const [q,c] of qs){
   if(seen.has(q&all))continue;
   seen.add(q&all);seen.add(c&all);
   const a=A&q,b=A&c,C=(B&q)|b,D=(B&c)|a;
   const wy=r*pop(a)+pop(C),wn=r*pop(b)+pop(D);
   if(Math.max(wy,wn)<=2**(r-1)) choices.push([Math.max(wy,wn),a,C,b,D,wy>=wn]);
  }
  choices.sort((x,y)=>x[0]-y[0]);
  for(const [_,a,C,b,D,first] of choices)
   if(first?go(a,C,r-1)&&go(b,D,r-1):go(b,D,r-1)&&go(a,C,r-1)){
    memo.set(key,true);return true;
   }
  memo.set(key,false);return false;
 }
 return go(root,0n,depth);
}
if(U.length!==121||solve(11)||!solve(12))throw Error("budget");
```
