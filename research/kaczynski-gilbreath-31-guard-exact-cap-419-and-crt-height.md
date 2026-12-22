# Sharp fresh-guard prime cap 419 for the 139-mark admissible Gilbreath tape

This refines [Gauss's exact 31 distinct guard prime theorem](https://github.com/eliottcassidy2000/math/commit/a610f58e2c0e7aa66704ce0a0a00953bb6fb3d9c). Keep Euclid's small-prime phases through 139 fixed. As before, the 66 residual half-offsets and the 139 prime marks are fixed. A 31-guard bank exists with all primes <=419, and **no such bank exists using only primes <=409**. Since 419 is the next prime, this is the exact minimum max prime among banks with the minimum count. Among cap-419 banks with 31 primes, the following bank simultaneously minimizes sum of primes (8081) and product of primes (183634973895311829267002269576871343061506580908666770404261058501240409727). The product is the exact CRT multiplier for the additional phases; this is a joint count/height frontier, conditional only for the eventual prime realization.

## Witness

Each row gives p, q, and the residual sites assigned to that guard (some guards may cover additional already assigned sites).
```
[149,30,[30,328,477]]
[173,111,[111,457,630]]
[181,40,[40,583,945]]
[193,3,[3,196,582]]
[281,55,[55,336,898]]
[191,89,[471]]
[269,255,[255,793]]
[349,72,[72,421]]
[359,108,[108,826]]
[271,118,[660,931]]
[307,226,[226,840]]
[373,300,[300,673]]
[331,163,[163,825]]
[233,24,[490,723]]
[313,170,[483,796]]
[223,213,[213,882]]
[197,14,[211,408]]
[229,122,[351,580]]
[419,283,[283,702]]
[199,69,[268,666]]
[383,358,[358,741]]
[347,310,[310,657]]
[211,124,[546,757]]
[251,57,[57,810]]
[317,4,[321,955]]
[157,9,[166,637]]
[257,190,[190,447]]
[179,61,[61,240]]
[163,9,[498,661]]
[167,145,[145,813]]
[409,58,[58,876]]
```

There are five triples, 25 pairs, one singleton. The prime list is rainbow and the assigned sites partition exactly the 66 residues. All selected phases avoid the 139 marked sites.

## Exhaustive proof, small search

Gauss's eight triple classes use just six primes, and the classes at 157 and 173 meet. Therefore a disjoint assignment of slots to any 31 guards (each selected class may be restricted to a subset of its covered slots) must use either four assigned triples and 27 pairs, or five assigned triples, 25 pairs and one singleton. There cannot be six assigned triples. For the search include every pair subset of a safe triple as well as every safe pair, and every possible singleton from any safe class. This makes it a proof for arbitrary overlapping covers, not only classes that are exactly disjoint.

Enumerate the 4- or 5-triple choices with distinct primes and disjoint slots. On the remaining slots, choose an uncovered slot with the fewest available rainbow pair or allowed singleton choices, branch over every such choice, and memoize the uncovered mask, used prime mask, and remaining singleton quota. For an optimized cost, keep the smallest cumulative sum/product seen at that state. Every branch decreases the uncovered set and the objective is monotone, so this is an exact exhaustive algorithm. There are only 14 feasible triple-choice starts combined at cap 409 or 419. At 409 all fail; at 419 the displayed certificate occurs. The full product optimization at cap 419 traversed 2197 recursive nodes with memoization, including pruned nodes. Sum optimization gave 2196. No dependence on a numerical LP or solver tolerance.

## Reproducible input and replay

```js
const gaps=[10,3,2,6,10,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8];
const fixed=[[3,2],[5,4],[7,4],[11,5],[13,12],[17,16],[19,7],[23,18],[29,4],[31,29],[37,29],[41,33],[43,33],[47,6],[53,36],[59,35],[61,6],[67,28],[71,5],[73,26],[79,22],[83,33],[89,23],[97,16],[101,1],[103,88],[107,25],[109,29],[113,26],[127,7],[131,41],[137,20],[139,37]];
const rem=[3,30,40,55,57,58,61,72,108,111,145,163,166,190,196,211,213,226,240,255,268,283,300,310,321,328,336,351,358,408,421,447,457,471,477,483,490,498,546,580,582,583,630,637,657,660,661,666,673,702,723,741,757,793,796,810,813,825,826,840,876,882,898,931,945,955];
const bit=i=>1n<<BigInt(i), off=[0];
for(let g of gaps)off.push(off.at(-1)+g);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const pr=Array.from({length:821},(_,i)=>140+i).filter(prime);
const pb=p=>bit(pr.indexOf(p)),full=(1n<<66n)-1n,C=[];
let rec=Array.from({length:961},(_,i)=>i).filter(x=>!off.includes(x)&&!fixed.some(([p,q])=>x%p===q));
if(rec.join()!=rem.join())throw Error("residual");
for(let p of pr){let bad=new Set(off.map(x=>x%p)),m=new Map();
 for(let i=0;i<rem.length;i++){let q=rem[i]%p;if(bad.has(q))continue;let l=m.get(q)??[];l.push(i);m.set(q,l)}
 for(let [q,l] of m)C.push({p,q,l})
}
function solve(cap){
let Cs=C.filter(c=>c.p<=cap),T=Cs.filter(c=>c.l.length===3).map(c=>({...c,m:c.l.reduce((a,i)=>a|bit(i),0n),b:pb(c.p)}));
let pairs=Array.from({length:66},()=>[]),sing=Array.from({length:66},()=>[]),pc=0;
for(let c of Cs){let b=pb(c.p);for(let i of c.l)sing[i].push({...c,m:bit(i),b,ls:[i]});for(let i0=0;i0<c.l.length;i0++)for(let j0=i0+1;j0<c.l.length;j0++){let i=c.l[i0],j=c.l[j0],x={...c,m:bit(i)|bit(j),b,ls:[i,j]};pairs[i].push(x);pairs[j].push(x);pc++}}
let nodes=0,memo=new Map(),best=null,bsol=null;
function dfs(m,used,s,sol,cost){
 nodes++;if(m===0n){if(s===0&&(best===null||cost<best)){best=cost;bsol=sol.slice()}return null}if(best!==null&&cost>=best)return null;
 let key=m.toString(36)+'|'+used.toString(36)+'|'+s;if(memo.has(key)&&memo.get(key)<=cost)return null;memo.set(key,cost);
 let opts=null;
 for(let i=0;i<66;i++)if(m&bit(i)){
  let ps=pairs[i].filter(x=>(x.m&m)===x.m&&!(x.b&used));if(s)ps=ps.concat(sing[i].filter(x=>!(x.b&used)));if(!ps.length){return null}if(!opts||ps.length<opts.length){opts=ps;if(opts.length===1)break}
 }
 for(let x of opts){let k=x.ls.length===1?1:0;dfs(m^x.m,used|x.b,s-k,sol.concat([x]),cost*BigInt(x.p));}
 return null;
}
let tcomb=0;
function tri(n,start,m,used,sol,s){if(!n){tcomb++;return dfs(m,used,s,sol,sol.reduce((a,x)=>a*BigInt(x.p),1n))}for(let j=start;j<T.length;j++){let c=T[j];
if((c.m&m)!==c.m||c.b&used)continue;let r=tri(n-1,j+1,m^c.m,used|c.b,sol.concat([{...c,ls:c.l}]),s);if(r)return r}return null}
tri(4,0,full,0n,[],0);tri(5,0,full,0n,[],1);let sol=bsol;return {cap,best:best?.toString()??null,pc,nodes,tcomb,sol:sol?.map(x=>[x.p,x.q,x.ls.map(i=>rem[i])])??null}}

let lower=solve(409),upper=solve(419);
if(lower.sol!==null||upper.best!=="183634973895311829267002269576871343061506580908666770404261058501240409727")throw Error("frontier");
console.log(lower,upper);
```

All claims still concern the bounded admissible tape and its composite guard covering. Under Dickson the CRT progression yields arbitrarily large actual prime runs, but no unconditional prime-run theorem follows.
