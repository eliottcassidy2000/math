# Exact composite-guard budgets for the relocated two-quartet frame

Keep the bridges and the root phases through 127 from the [114-point admissible envelope](https://github.com/eliottcassidy2000/math/blob/acf2b038256496bb8e07b2b0ecf25f0f553d5c70/research/fermat-gilbreath-relocated-quartets-admissible-full-frame.md). Each branch has 46 still-uncovered skipped odd positions. Giving each a fresh prime works, but with the bridges and phases fixed the sharp counts of **additional** distinct primes are:

| First \ Second | 33534 | 35334 | 51534 | 53334 |
|:--|--:|--:|--:|--:|
| 33534 | 24 | 24 | 24 | 25 |
| 35334 | 24 | 24 | 24 | 25 |
| 51534 | 24 | 24 | 24 | 25 |
| 53334 | **23** | 24 | 24 | 25 |

As in the [primitive placement catalogue](https://github.com/eliottcassidy2000/math/blob/8193c7373b37ea9036ab01fdacf698412cc91dab/research/gilbreath-wheel1155-complete-primitive-placements-ladder-factorization.md), an address has more than one layer. All sixteen tapes have the same fourth row and the same window locations, but the exact certificate prices depend on the raw branches. These optima do not range over different bridges or choices of earlier phases.

## Exact reduction

For each odd prime 127<p≤625, put the uncovered offsets into residue classes mod p and discard any class containing a retained offset. Root phase −2r mod p can kill all sites in any remaining class r, but only one such class is allowed for any one p. A prime beyond 625 can kill only one of these offsets at a time. Any uncovered singles can in fact be assigned distinct such primes greater than 1250 without touching retained sites.

Offset 82 is isolated in all sixteen lists. The nonsingletons are pairs except for the class {175,312,586} mod 137, available exactly for first branch 51534 or 53334. In a cover, assign each skipped position to one of its chosen primes, arbitrarily if several kill that site. This partitions the offsets into disjoint credited groups; count a pair as one saved prime and a triple as two. Any credited pair from a triple is legal too. Conversely every disjoint assignment with distinct prime labels extends to a CRT bank by adding the singles.

The integer problem is therefore an exact distinct-prime matching with one optional triple. The replay tries decreasing pair counts with and without it. Dummy sites encode the specified number of unmatched sites, each with artificial nonconflicting colors used only for search. The search chooses an uncovered site with the fewest available options and branches over all of them. Every claimed optimum returns a matching certificate, and every larger possible savings is exhausted. The guard bank still reduces realization of a particular consecutive-prime tape to simultaneous primality of its retained tuple; it does not prove that primality.

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127],
R=[527,527,527,527,9,10,13,10,6,2,11,22,34,1,16,51,43,31,45,4,70,29,50,70,67,18,83,68,14,86];
const ok=i=>P.every((p,j)=>(R[j]+2*i)%p!==0);
const U=[0,3,5,6,8,11,14,18],S=[172,382], all=new Set([0,625]);
for(const s of S)for(const u of [...U,-15,-10,-6,-4])all.add(s+u);
for(let [i,b] of [[0,157],[190,367],[400,625]]){all.add(i);while(i<b){let j=Math.min(i+8,b);while(j>i&&!ok(j))j--;if(j===i)throw Error('bridge');all.add(i=j);}}
const W=['33534','35334','51534','53334'],F=[],variable=new Set(S.flatMap(s=>[3,5,6,8].map(x=>s+x)));
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2;};
for(const a of W)for(const b of W){
 const V=new Set([...all].filter(x=>!variable.has(x)));
 for(const [s,w] of [[172,a],[382,b]]){let x=s;for(const g of w)V.add(x+=+g);}
 const skipped=Array.from({length:626},(_,x)=>x).filter(x=>ok(x)&&!V.has(x)),groups=[];
 for(let p=128;p<=625;p++)if(prime(p)){
  const no=new Set([...V].map(x=>x%p)),C=new Map();
  for(const x of skipped){const r=x%p;if(!no.has(r))C.set(r,[...C.get(r)??[],x]);}
  for(const [r,z] of C)if(z.length>1)groups.push({p,r,z});
 }
 if(skipped.length!==46||skipped.filter(x=>!groups.some(g=>g.z.includes(x))).join()!=='82'||groups.some(g=>g.z.length>3)||groups.filter(g=>g.z.length===3).length>1)throw Error('candidate sets');
 F.push({a,b,groups,skipped});
}
function solve(g,V,limit=5000000){
 let U=new Set(V),pr=new Set(),out=[],i=0;let by=new Map(V.map(x=>[x,g.filter(a=>a.z.includes(x))]));
 function dfs(){if(!U.size)return true;if(++i>limit)return false;let E=null;
 for(let x of U){let p=by.get(x).filter(a=>!pr.has(a.p)&&a.z.every(x=>U.has(x)));if(!E||p.length<E.length)E=p;if(E.length<2)break;}
 if(!E.length)return false;
 for(let e of E){for(let x of e.z)U.delete(x);pr.add(e.p);out.push(e);if(dfs())return true;out.pop();pr.delete(e.p);for(let x of e.z)U.add(x);}
 return false;}
 return {sol:dfs()?out:null,i};
}
function opt(f){
 let best=-1,witness=null,total=0;const triple=f.groups.find(g=>g.z.length===3);
 for(let take of [false,true]){if(take&&!triple)continue;
  let V=f.skipped.filter(x=>x!==82&&(!take||!triple.z.includes(x)));
  let G=f.groups.filter(a=>a.z.length===2 || !take).flatMap(g=>g.z.length===2?[g]:g.z.flatMap((x,i)=>g.z.slice(i+1).map(y=>({...g,z:[x,y]})))).filter(a=>(!take||a.p!==triple.p)&&a.z.every(x=>V.includes(x)));
  for(let k=Math.floor(V.length/2);k>=0;k--){if(k+2*(+take)<=best)break;let D=Array.from({length:V.length-2*k},(_,i)=>1000+i);
   const o=solve(G.concat(D.flatMap((y,j)=>V.map((x,i)=>({p:5000+j*100+i,z:[x,y]})))),V.concat(D),2e6);total+=o.i;if(o.i>2e6)throw Error('incomplete');
   if(o.sol){best=k+2*(+take);witness=[...(take?[triple]:[]),...o.sol.filter(a=>a.p<1000)];break}
  }
 }return {cost:46-best,total,witness};
}
for(let f of F){f.opt=opt(f);console.log([f.a,f.b,f.opt.cost,f.opt.total]);}
if(F.map(f=>f.opt.cost).join()!=='24,24,24,25,24,24,24,25,24,24,24,25,23,24,24,25')throw Error('guard matrix');
```
