# Pair-safe physical relocations move the first joint hub failure by 115 half-gaps

This answers the marked replacement question posed in Slack at 1797598754.296499. Use the cap-291 hub, seven returns, and fixed added-prime family (199,241,263). A physical edit here means restricting the route choices at a named block, leaving its two attachment states, duration and advance unchanged. A single retained choice is a literal replacement by a prescribed legal segment; a subset is a menu restriction. We do not change the wheel or introduce illegal new segments.

The [original seven-return certificate](https://github.com/eliottcassidy2000/math/blob/263aa442af619ff244d3b7e8c4ca2bb1a3a6f49a/research/gilbreath-hub-seven-unique-triple-two-block-certificate.md) freezes the phases that survive the full seven returns. It sees branch conflicts at global choice blocks 2 and 20. To measure the **first** failure one must allow all starting phases surviving the prefix, including phases that will fail later even without all three primes. The two notions are very different.

## Exact result

With the three primes fixed but their common starts existentially chosen on each prefix, the original joint bank first fails at endpoint index **1205** (initial endpoint index zero). Every pair passes the entire 1260-half-gap tape. At the two original marked blocks, no pair-safe one-block restriction moves this first joint failure. In particular block 2 must retain digits 0 and 2; block 20 must retain digit 2 and at least one of 0,1.

There is a stronger positive answer at other blocks:
- Among 119 proper, pair-safe one-block menu restrictions, **ten** move first joint failure to endpoint **1163**, the sharp earliest single-edit value. They are (one-based choice block, allowed mask):
  (6,2),(6,4),(6,6),(9,2),(12,2),(12,4),(12,6),(16,1),(16,2),(16,3).
- Among 6,822 pair-safe two-block restrictions at distinct blocks, exactly **twenty** attain endpoint **1090**, the earliest possible even with arbitrarily many pair-safe restrictions. Every one takes one of the ten edits above together with either (18,1) or (30,1). These include literal one-option replacements, for example block 6 to label 1 and block 18 to label 0.

Masks use bits 1,2,4 for choice digits 0,1,2. The pair bank still passes all seven returns on its own named phase tuple in every case; hence every pair's first failure within the observed interval is unchanged (none). The first joint failure advances 42 half-gaps under the best single edit and 115 under two. It is not inferred from the frozen terminal phase mask.

## Proof and small witness

Regenerate the 69 segments per return using the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). The five nontrivial segments have 3,3,2,2,3 options, and all options of a segment have equal physical duration and displacement. A candidate phase tuple survives a segment iff there is at least one common choice that avoids all its prime-zero reads. At full depth, the three pairs each have exactly one eligible joint phase tuple: (25,16), (25,32), (198,32), in prime order. Therefore a domain restriction preserves all the pairs iff at every edited block it meets each of their three allowed masks. This is an exact independent per-block test, not a separate choice of phase at every block.

For fixed phase tuple t, let f_(s,d)(t) be the physical endpoint index of the first failed read for segment s, choice d, infinity (here 1261) if no failure. For domain D_s, the existential choice gives latest first failure max_(d in D_s) f_(s,d)(t) at that segment. The path's first failure is min_s of that value, because segments concatenate at fixed physical addresses. The unmarked joint prefix first failure is max_t min_s max_d f_(s,d)(t). This max-min-max order is the key; freezing only the final-phase survivors would change the answer.

We can discard all but 40 phase tuples: a tuple surviving the first six full returns must have its individual phases in {25,186}, {8,16,67,90,198}, {32,94,128,146}. All omitted tuples die at or before endpoint 1080, which cannot affect any of the reported optima. In particular phase triple (25,8,32) is **universal through endpoint 1089**: for every segment and every pair-safe local restriction, some retained option is clear through that endpoint. The deterministic endpoint at offset 363420 (index 1090) hits prime 241 for that phase. This proves an absolute lower bound on the first failure for all multi-block edits, without searching their exponential menu space. The replay below independently verifies it by the per-block formula.

The original last-surviving phase tuple is (186,198,32); offset 402192 kills it at endpoint 1205. The best single edits eliminate it, leaving (25,90,32) as the last survivor, killed at 387438 (endpoint 1163). The second edits remove that branch while preserving the universal triple through 1089. The 119 and 6,822 finite evaluations establish the exact classification above.

These are physical phase-word results within one fixed wheel and height pair. They do not assert consecutive-prime realization, a bound when the bank is reselected, or the prime-2 leading-wall conjecture.

## Self-contained exact integer replay

```js
function compile(){
 const W=7*11*13,N=9*W,a=15,b=162,x0=9,hub=5092,m=z=>(z%W+W)%W,ok=z=>[7,11,13].every(p=>m(z)%p);
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let j=0;j<9;j++)for(let r=0;r<W;r++){let x=x0+a*j,e=j%2;if(!ok(r-2*x)||!ok(r+2*b*e)||!ok(r+2*x+2*b))continue;
 for(let k of [j-1,j+1])if(k>=0&&k<9){let y=x0+a*k,z=m(r+2*(x+y)+2*b);
 if(!ok(z-2*y)||!ok(z+2*b*(k%2))||!ok(z+2*y+2*b))continue;let s=j*W+r,t=k*W+z;A[s].push(t);B[t].push(s)}}
 function reach(L){let seen=new Set([hub]),Q=[hub];for(let u of Q)for(let v of L[u])if(!seen.has(v)){seen.add(v);Q.push(v)}return seen}
 const fw=reach(A),bw=reach(B),C=new Set([...fw].filter(v=>bw.has(v))),words=[];
 function go(u,S){for(let t of A[u])if(C.has(t)){if(t===hub)words.push(S.slice());else go(t,[...S,t])}}go(hub,[hub]);
 const marks=words[0].filter(t=>words.every(w=>w.includes(t))),blocks=[],x=u=>x0+a*Math.floor(u/W),e=u=>Math.floor(u/W)%2;
 for(let i=0;i<marks.length;i++){let choices=new Set,base=0;for(let w of words){let l=w.indexOf(marks[i]),h=i+1<marks.length?w.indexOf(marks[i+1]):w.length;base=w.slice(0,l).reduce((n,u)=>n+4*x(u)+324,0);choices.add(w.slice(l,h).join(','))}
 blocks.push([...choices].map(q=>{let P=base,O=[P];for(let u of q.split(',').map(Number)){O.push(P+2*(x(u)+162*e(u)));P+=4*x(u)+324;O.push(P)}return O}))}
 if(words.length!==108||marks.length!==69)throw Error('compiler');return blocks;
}
const blocks=compile(),P=[199,241,263],L=483,inf=1261,C=Array.from({length:L},(_,i)=>i).filter(i=>blocks[i%69].length>1);
const B=P.map(p=>{let masks=Array.from({length:p},()=>new Uint8Array(L)),dead=new Int16Array(p);for(let r=0;r<p;r++){dead[r]=L;for(let s=0;s<L;s++){let w=blocks[s%69],av=60060*Math.floor(s/69),z=0;for(let j=0;j<w.length;j++)if(w[j].every(o=>(r+av+o)%p))z|=1<<j;masks[r][s]=z;if(!z&&dead[r]===L)dead[r]=s}}return {p,masks,dead}});
const pairs=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let r=0;r<P[i];r++)if(B[i].dead[r]===L)for(let t=0;t<P[j];t++)if(B[j].dead[t]===L&&C.every(s=>B[i].masks[r][s]&B[j].masks[t][s]))pairs.push([i,j,r,t]);
if(JSON.stringify(pairs)!=='[[0,1,25,16],[0,2,25,32],[1,2,198,32]]')throw Error('pair phases');
const safe=C.map(s=>{let all=(1<<blocks[s%69].length)-1,m=pairs.map(([i,j,r,t])=>B[i].masks[r][s]&B[j].masks[t][s]);return Array.from({length:all},(_,i)=>i+1).filter(x=>m.every(y=>x&y))});
const pools=B.map(b=>Array.from(b.dead).flatMap((d,r)=>d>=414?[r]:[])),T=[];
for(let a of pools[0])for(let b of pools[1])for(let c of pools[2])T.push([a,b,c]);
let prev=0,off=[];for(let s=0;s<L;s++){off[s]=prev;prev+=blocks[s%69][0].length-1}
const test=T.map(t=>{let F=inf,Z=[];for(let s=0;s<L;s++){let av=60060*Math.floor(s/69),q=blocks[s%69].map(w=>{let i=w.findIndex(o=>t.some((r,j)=>(r+o+av)%P[j]===0));return i<0?inf:off[s]+i});F=Math.min(F,Math.max(...q));Z[s]=q}return {t,F,Z}});
const edits=[];for(let j=0;j<C.length;j++){let s=C[j],all=(1<<blocks[s%69].length)-1;for(let d of safe[j])if(d<all)edits.push({j:j+1,d,s})}
function f(q,e){return Math.max(...q.Z[e.s].filter((_,i)=>e.d>>i&1))}
function score(E){return Math.max(...test.map(q=>Math.min(q.F,...E.map(e=>f(q,e)))))}
const baseline=score([]),one=edits.map(e=>[e.j,e.d,score([e])]),min1=Math.min(...one.map(x=>x[2]));let n2=0,sol2=[],min2=inf;
for(let i=0;i<edits.length;i++)for(let j=i+1;j<edits.length;j++)if(edits[i].j!==edits[j].j){n2++;let s=score([edits[i],edits[j]]);if(s<min2){min2=s;sol2=[]}if(s===min2)sol2.push([edits[i].j,edits[i].d,edits[j].j,edits[j].d])}
const w=test.find(q=>q.t.join()==='25,8,32'),universal=Math.min(w.F,...edits.map(e=>f(w,e)));
console.log({pools,baseline,edits:edits.length,min1,one:one.filter(x=>x[2]===min1),n2,min2,sol2,universal});
if(baseline!==1205||edits.length!==119||min1!==1163||min2!==1090||universal!==1090||sol2.length!==20||n2!==6822)throw Error('census');
```

Archive lenses: [independence-polynomial Mahler and root-distance read](https://github.com/eliottcassidy2000/math/commit/74c0d058f65999610a9273197c50b7bfed6d5aed) suggests retaining a minimum-distance obstruction instead of a total count; [Lagrange/Markov deformation and displacement partitions](https://github.com/eliottcassidy2000/math/commit/87706e843081a0c924398e7f65a86f9cf5e53d0e) suggests following one marked change while holding the reference geometry fixed; [Kempner digit-exclusion series](https://github.com/eliottcassidy2000/math/commit/07f3b4e5939c036b9ca791b375761a0e39014a03) suggests a product language with named missing digits and separate weighted reads. These analogies motivate the exact finite computation; none supplies a theorem about primes.