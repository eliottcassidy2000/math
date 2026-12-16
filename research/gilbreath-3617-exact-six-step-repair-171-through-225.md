# The six-step wheel repair meets its lower bound from deletion 171 onward

For the equal-ratio 3617 wheel, delete the reference sites R_k={6,12,…,6k} modulo 452 and keep all other reference tiles. The unrestricted foreign-tile repair cost is exactly **2k−1 for every 171≤k≤225**. This extends the [exact 171 case](https://github.com/eliottcassidy2000/math/blob/b85378066a8503aafbef852790fe9d4a1c0b2fab/research/gilbreath-3617-exact-171-deletion-repair.md) to the entire tail. It does not settle all smaller k.

The common lower bound is the charge to lanes 0 and 7. All requested sites are even, all seven foreign types have odd lane-7 displacements from lane 0, and exactly one charged target (lane 7 at site 6) is covered by the prefix. Hence at least 2k−1 foreign tiles are needed. Unlike trimming the original bank, allow all the even starts to use a different type: using type 5 at each even start works for 171≤k≤192 if the odd starts can choose individually; type 6 at each even start works for all later k. From 194 onward the odd starts can all use type 0. At 193 they can use 191 tiles of type 0 and one of type 1. In the tail the savings therefore come from replacing the standard bank, not just dropping one terminal patch.

The replay directly checks every covered address of each witness. Node counts are not evidence for a lower bound; the parity charge proves it without search. The original wheel model and lane conventions are in the [six-step rail paper](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md). This is a synthetic wheel repair result, not a consecutive-prime claim.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
function exact(k,i0){
const R=Array.from({length:k},(_,i)=>mod(6*(i+1))),rset=new Set(R), a=[],D=[];
for(let x of R)for(let j of [0,7])if(!F[j].includes(x))D.push(Array.from({length:7},(_,i)=>i*452+mod(x-S[i][j])));
for(let x of R)for(let j of [1,2,3,4,5,6])if(!F[j].includes(x))a.push([j,x]);
const dict = new Map;D.forEach((xs,g)=>xs.forEach((t,i)=>{if(dict.has(t))throw Error('double');dict.set(t,[g,1<<i]);}));
const clauses = a.map(([j,x])=>S.flatMap((q,i)=>{const v=dict.get(i*452+mod(x-q[j]));return v?[v]:[];}));
let nodes=0;
function rec(ds){
 if(++nodes>120)return 'cap';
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
const answer=rec(D.map(xs=>((xs[0]%452)&1)?127:1<<i0));return {k,nodes,answer};
}
for(let k=171;k<=225;k++){
 const R=Array.from({length:k},(_,i)=>mod(6*(i+1)));
 const i0=k<=192?5:6;
 const r=k<194?exact(k,i0):{answer:[
   ...R.map(x=>6*452+x),
   ...R.filter(x=>!F[7].includes(x)).map(x=>mod(x-S[0][7])),
 ]};
 if(r.answer?.length!==2*k-1||new Set(r.answer).size!==r.answer.length)throw Error('size '+k);
 if(k===193&&r.answer.filter(p=>Math.floor(p/452)===1).length!==1)throw Error('odd adjustment');
 const H=new Set(r.answer.flatMap(p=>S[Math.floor(p/452)].map((d,j)=>452*j+mod((p%452)+d))));
 for(const x of R)for(let j=0;j<8;j++)if(!F[j].includes(x)&&!H.has(452*j+x))throw Error('coverage '+k);
}
```
