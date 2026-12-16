# Eighteen middle cases of the cyclic six-step repair tariff

The optimum is 2k for k=126,…,143. This fills the first eighteen cases after the [unit-propagation closure through 125](https://github.com/eliottcassidy2000/math/blob/733e5e0e457c47a4b53b4611deeb05d8bc976f2b/research/gilbreath-3617-six-step-rail-price-drop-109.md). Together with the [matching constructions at 171–225](https://github.com/eliottcassidy2000/math/blob/e5c6eda03e623b98a10de5a66fd84a117c7c68fc/research/gilbreath-3617-exact-six-step-repair-171-through-225.md), it leaves k=144,…,170 to test. The relevant lower bound is a parity-separated slot count. Every valid 2k−1 repair must use exactly one tile in each slot, since lanes 0 and 7 cannot share a tile on the even sites and the prefix saves precisely one lane-7 slot. The following branches on an uncovered contact, with seven options at most. Domains record a single tile type per slot. In each branch a compatible tile is chosen; on return it can be removed for subsequent alternatives to avoid exploring the same choices in several orders. Contradictions certify absent repairs; hitting the cap would not. The upper bound is the published type-5/type-1 paired construction. No prime-array claim.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
function exact(k){
const R=Array.from({length:k},(_,i)=>mod(6*(i+1))),rset=new Set(R), a=[],D=[];
for(let x of R)for(let j of [0,7])if(!F[j].includes(x))D.push(Array.from({length:7},(_,i)=>i*452+mod(x-S[i][j])));
for(let x of R)for(let j of [1,2,3,4,5,6])if(!F[j].includes(x))a.push([j,x]);
const dict = new Map;D.forEach((xs,g)=>xs.forEach((t,i)=>{if(dict.has(t))throw Error('double');dict.set(t,[g,1<<i]);}));
const clauses = a.map(([j,x])=>S.flatMap((q,i)=>{const v=dict.get(i*452+mod(x-q[j]));return v?[v]:[];}));
let nodes=0;
function rec(ds){
 if(++nodes>30000)return 'cap';
 let redo=true;
 while(redo){
  redo=false;let best=null;
  for(const clause of clauses){
   if(clause.some(([g,m])=>ds[g]===m))continue;
   const opts=clause.filter(([g,m])=>ds[g]&m);
   if(!opts.length)return null;
   if(opts.length===1){const [g,m]=opts[0];ds[g]=m;redo=true;continue;}
   if(!best||opts.length<best.length)best=opts;
  }
  if(redo)continue;
  if(!best)return ds.map((m,g)=>D[g][31-Math.clz32(m&-m)]);
  for(const [g,m] of best){if(!(ds[g]&m))continue;const nd=ds.slice();nd[g]=m;const out=rec(nd);if(out)return out;ds[g]&=~m;}
  return null;
 }
}
const answer=rec(Array(D.length).fill(127));return {k,nodes,answer};
}
const expected=[31,35,77,57,93,161,279,455,757,1177,1715,2565,6341,6543,9587,16195,25419,28795];
for(let k=126;k<=143;k++){
 const r=exact(k);if(r.nodes!==expected[k-126]||r.answer!==null)throw Error(JSON.stringify(r));
}
```
