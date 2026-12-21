# Complete cap-six compiler under new prime wheels: hereditary restriction and six-million-fold effects

Gauss's [old-catalog pricing under added primes](https://github.com/eliottcassidy2000/math/blob/ded5b2a26ccffc253da6d5181599dc7be6e9f0ff/research/gauss-gilbreath-old-primitive-price-under-new-wheel-primes.md) allows larger connector symbols while keeping the primitive tile alphabet capped at five. This is deliberately a lower bound. Enlarge **both** the connector and tile alphabet to six and finish the exact local compiler on the same 527→622, span625 frame with local cutoff39.

## Hereditary primitive restriction lemma

For fixed alphabet cap, old wheel, marked start/end state, physical span and observed word, the old label fiber factors as a Cartesian product at its common marked seams. Fix the new prime's root phase. Requiring every internal site to avoid that prime is then a conjunction of independent per-piece conditions on exactly those factors, because their absolute spans and state boundaries agree. Thus:

> A new-wheel primitive fiber of cardinality at least two must be contained in an old-wheel primitive fiber of the same alphabet and frame, or split at the old common seams into such subsets.

Filtering may create *more* common seams, but cannot erase an old common seam. It is therefore exact to filter the entire old primitive catalogue and also enforce the new prime along ordinary connecting paths. No new primitive label group has to be guessed for the stronger wheel. The only genuine new tiles in the comparison with the old calculation are caused by **enlarging the symbol alphabet**, not by the prime restriction itself.

## Exact cap-six results

Use the four-entry right-edge state, with all six symbols available both inside and outside pieces. Construct reachable old-wheel states from the actual permitted four-gap histories at the specified physical root. In the fixed frame there are 5,376 states, 3,292,670 ambiguous local groups through span39, and 34,641 primitive groups, with maximum local multiplicity17. The expanded catalogue gives these exact maxima over root phases:
```
added prime   old cap-five tiles / cap-six connectors    full cap-six local compiler   phase
13                    no carrier                          no carrier                    —
17                    393216                              4623163195392                 4
19                    5308416                             16647192576000                8
23                    4718592                             57076088832000                4
```
The respective multiplicative gains are 11,757,312; 3,136,000; and 12,096,000. Each maximum is attained at the unique displayed root phase. In particular mod19 no longer favors phase18: the complete cap-six optimization selects phase8, with value 16,647,192,576,000, while phase18 gives 5,136,847,994,880. In an attaining phase8 packing every nontrivial piece uses symbol6 in at least one alternative. Their factors have multiplicities 2,3,4,5,6,7,8,12, so the old binary/ternary/quaternary catalogue cannot approximate this by a small price correction.

Here is the exact mod19 phase census (zero phases do not admit a physical carrier):
```
phase8   16647192576000
phase9   11626610688000
phase18   5136847994880
```
The phenomenon is a joint arithmetic-state effect: increasing the alphabet permits new integral lifts inside the comparison, not merely a connector between unchanged old pieces. The theorem optimizes the **local span-39 compiler**, not all possible full-apex fibers without local boundaries.

## Replay

```js
function build(cap,K){const W=1155,ok=x=>x%3&&x%5&&x%7&&x%11,start=527,target=625,states=Array.from({length:626},()=>new Map),all=[],id=new Map;
function put(s,E){let key=s+":"+E.join();if(!id.has(key)){let i=all.length;id.set(key,i);states[s].set(E.join(),i);all.push({s,E});}return id.get(key)}
function init(s,E,k){if(k===4){put(s,E);return}for(let g=1;g<=cap;g++){let t=s+g;if(ok(start+2*t)){let x=g,A=[g];for(let y of E)A.push(x=Math.abs(x-y));init(t,A,k+1)}}}init(0,[],0);
let T=[];for(let s=0;s<target;s++)for(let i of states[s].values()){let E=all[i].E,A=Array.from({length:cap},()=>[]);for(let g=1;g<=cap;g++){let t=s+g;if(t>target||!ok(start+2*t))continue;let x=g,v=[g];for(let y of E)v.push(x=Math.abs(x-y));let d=v.pop(),j=put(t,v);A[d].push(j)}T[i]=A}for(let i of states[target].values())T[i]=Array.from({length:cap},()=>[]);
let P=[],groups=0,max=0;for(let i=0;i<all.length;i++){let s=all[i].s,M=new Map();function rec(i,w,path){if(w.length){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(path);else M.set(k,{i,w,paths:[path]})}for(let e=0;e<cap;e++)for(let j of T[i][e])if(all[j].s-s<=K)rec(j,w+e,path.concat(j))}rec(i,"",[]);
for(let g of M.values())if(g.paths.length>1){groups++;max=Math.max(max,g.paths.length);let B=g.paths.slice(1).map(x=>new Set(x.slice(0,-1).map((j,t)=>t+":"+j))),common=g.paths[0].slice(0,-1).some((j,t)=>B.every(x=>x.has(t+":"+j)));if(!common)P.push({i,j:g.i,w:g.w,paths:g.paths})}}
return {cap,K,all,T,P,groups,max}}

const C=build(6,39),{cap,all,T,P}=C,W=1155,id=new Map(all.map((x,i)=>[x.s+":"+x.E.join(),i])),order=all.map((_,i)=>i).sort((a,b)=>all[a].s-all[b].s),G=all.map(()=>[]);
if(all.length!==5376||C.groups!==3292670||P.length!==34641||C.max!==17)throw Error("catalog");
const expected={13:"0",17:"4623163195392",19:"16647192576000",23:"57076088832000"};
for(let p of [13,17,19,23]){
 for(let i=0;i<G.length;i++)G[i]=[];
 for(let g of P){let counts=new Uint8Array(p);
  for(let a of g.paths){let mask=0;for(let j of a)mask|=1<<((p-(2*all[j].s)%p)%p);for(let r=1;r<p;r++)if(!(mask>>r&1))counts[r]++}
  if(counts.some(x=>x>1))G[g.i].push({j:g.j,counts,g});
 }
 let max=0n,rs=[],phase=[];
 for(let r=1;r<p;r++){
  const good=s=>(r+2*s)%p!==0;if(!good(625))continue;let val=all.map(()=>0n);
  function init(s,E,k){if(k===4){val[id.get(s+":"+E.join())]=1n;return}
   for(let g=1;g<=cap;g++){let t=s+g,q=527+2*t;if(q%3&&q%5&&q%7&&q%11&&good(t)){let x=g,A=[g];for(let y of E)A.push(x=Math.abs(x-y));init(t,A,k+1)}}}
  init(0,[],0);
  for(let i of order)if(val[i]){
   for(let a of T[i])for(let j of a)if(good(all[j].s)&&val[i]>val[j])val[j]=val[i];
   for(let x of G[i])if(x.counts[r]>1){let n=val[i]*BigInt(x.counts[r]);if(n>val[x.j])val[x.j]=n;}
  }
  let b=0n;for(let i of order)if(all[i].s===625&&val[i]>b)b=val[i];phase.push([r,b.toString()]);
  if(b>max){max=b;rs=[];}if(b===max&&b)rs.push(r);
 }
 if(max.toString()!==expected[p]|| (p!==13&&rs.join()!==({17:"4",19:"8",23:"4"}[p])))throw Error("phase "+p);
 console.log({p,max:max.toString(),rs,phase});
}
```

To see why the catalogue is complete, each group is formed by exhaustive local paths of span≤39 from a reachable old-wheel marked state, grouped by its full observation word and terminal state. A nonprimitive group has a common marked cut, so its path set is the product of the two subgroups; recursive splitting gives primitive pieces. Their new-prime filters factor at those same cuts. A surviving singleton group is simply an ordinary sequence of moves. Conversely every piece and connector in the compiler is legal and has a fixed observed word, length and marked endpoint; their Cartesian product gives a common global fourth-row observation in the exact physical frame.

This is a rigorous finite-wheel comparison and local-gluing optimum, not a statement that prime tuples or consecutive primes realize any of these synthetic families.
