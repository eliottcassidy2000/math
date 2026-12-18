# Uncapped prime banks: sharp shift-first budgets for the six-chunk profile

The [joint scan with minimum-size prime banks](https://github.com/eliottcassidy2000/math/blob/94ed599f490e3a3a1075c9cba4cac0c147b28459/research/gilbreath-six-chunk-joint-prime-shift-erasure-budget.md) fixes those banks before minimizing the shifts. Reverse the optimization: first minimize the shifts, allowing **any number of prime labels**. Then minimize the largest permitted prime at that shift count. The 62 wheel survivors of the fixed 576-word profile give:

| Lost prime labels | Minimum shifts | Number of minimum shift sets with no ceiling | Least ceiling at that shift count | Unique shift set at that ceiling |
|---:|---:|---:|---:|---|
| 0 | 2 | 14 | 5209 | 80,144 |
| 1 | 2 | 14 | 211906789 | 120,144 |
| 2 | 3 | 13 | 15394087 | 0,144,222 |
| 3 | 3 | 3 | 1523266429 | 54,68,270 |

Each shift read supplies every selected prime divisibility test at that marked shift. A prime still counts only once per word even if it hits several shifts. The least ceiling is not monotone in erasures across table rows, since the allowed number of shifts itself changes. This problem does not require a minimum prime-bank size and does not answer the all-nine histogram test.

## Exact replay

Run the [full factor-bank replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md) up to function solve. The list ps is exhaustive because every proper prime veto divides some marked entry. Build a word-by-prime matrix whose entries are 16-bit shift masks. On the first pass, identical masks in a row may be grouped if their **multiplicities** are preserved, since their prime labels are different. On the second pass retain each name. For a fixed shift set and required demand d, the ceiling is the maximum over words of the d-th smallest prime still available. Taking all names below the ceiling simultaneously attains it, so no prime subset search is needed.

```js
const ps=[...maps[0].keys()].sort((a,b)=>a-b);
const M=E.map(n=>ps.map(p=>[p,H.reduce((z,h,j)=>z|((n+h!==p&&(n+h)%p===0)?1<<j:0),0)]).filter(v=>v[1]));
const G=M.map(row=>{
 const q=new Map();
 for(const [,z] of row)q.set(z,(q.get(z)??0)+1);
 return [...q].sort((a,b)=>b[1]-a[1]);
}).sort((a,b)=>a.length-b.length);
const ans=Array.from({length:4},()=>({min:17,sets:[]}));
for(let z=1;z<1<<16;z++){
 const k=pop(BigInt(z));let v=4;
 for(const row of G){
  let c=0;
  for(const [m,w] of row)if((m&z)&&(c+=w)>=v)break;
  v=Math.min(v,c);if(!v)break;
 }
 for(let h=0;h<v;h++){
  const a=ans[h];if(k<a.min){a.min=k;a.sets=[];}
  if(k===a.min)a.sets.push(z);
 }
}
const out=ans.map(({min,sets},i)=>{
 let cap=Infinity,choose=[];
 for(const z of sets){
  let c=0;
  for(const row of M){
   const a=row.filter(([,m])=>z&m);
   c=Math.max(c,a[i]?.[0]??Infinity);
  }
  if(c<cap){cap=c;choose=[];}
  if(c===cap)choose.push(H.filter((_,j)=>z>>j&1));
 }
 return [min,sets.length,cap,choose];
});
if(JSON.stringify(out)!=='[[2,14,5209,[[80,144]]],[2,14,211906789,[[120,144]]],[3,13,15394087,[[0,144,222]]],[3,3,1523266429,[[54,68,270]]]]')throw Error('shift census');
```

This is a finite prime/shift tradeoff, not a result about the leading Gilbreath column.
