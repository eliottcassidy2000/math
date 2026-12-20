# Exact magnitude-query frontier for the row-110 seed: 47 and 761 wheels

The full-tape query cost in [Hardy's decomposition](https://github.com/eliottcassidy2000/math/blob/bbb25240389841e85fa8b1c0421e79b81027e259/research/hardy-gilbreath-wheel-full-tape-optimal-query-cost.md) is deliberately much larger than the seed's cost. For the 262,144-gap prefix, under the same **47-wheel**, the sharp budget for the **entire integer row 110** is **five adaptive reads in the worst case**, versus **six fixed**. On the observed prime tape only **four** reads are necessary and sufficient, and a worst-case-optimal adaptive policy takes four on that tape. At **761**, just **one** read suffices (fixed or adaptive, even for the worst compatible tape). The cutoff 761 for one read is sharp. At 1,223 there are no reads, independently agreeing with [Weil](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md) and orthogonal to [the sparse zero-query panels](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md). The raw bands and parities, start 3, and prime tests are supplied; no other prime position is supplied. The earlier leading wall is safe on every compatible tape in these runs. On the observed transcript the seed is the known common prime seed and row 112 is binary. Other query replies can select different, nonbinary seeds; the minimax task is **identify the seed**, not assert all seeds satisfy the observed cap.

## The four remaining variables at 47

Cut the live wheel graph at singleton position layers. Each gap section has one independent variable whose options are its compatible paths. Using a reduced ordered multiway diagram, fold integer-valued functions of those variables, not independent scalar boxes. A node tests one section and has one child per legal path. An update applies absolute difference pointwise to the two parent functions by splitting on their least available section; repeated child lists and constant nodes are merged. This gives exact functions over the full compatible Cartesian product of **section paths**. A fixed cell can drop every variable; no actual gap is needed to fill a nonvariable position.

At depth 110 only 37 cells vary and only four sections remain active:
```
raw ranges [149678,149681), [149685,149688), [202315,202318), [224658,224660)
path labels by high-band bitmask: (4,2,1), (4,2,1), (6,5,3), (2,1).
```
The first two sections jointly choose this output class on their local range, with rows and columns in the displayed option order:
```
A B C
B B B
B B D
```
The third section distinguishes option 6 from both 5 and 3; the fourth distinguishes both its options. Their output ranges are disjoint and no section depends on another's output. Under the actual input the first two sections choose row 3, column 1, i.e. class B. The 54 combinations on these four variables yield exactly 16 possible whole seed rows.

To identify the first range with named binary reads, the worst case needs at least three: any first read concerns one variable, and on the branch containing row 1 (or column 3) there are three possible outputs by varying the other variable. Conversely first ask whether row 1 holds, at raw index 149680. If yes identify the column with two queries. If no, ask whether column 3 holds, at 149685. A no resolves the target to B immediately; a yes costs one more read to distinguish rows 2 and 3. Thus on the actual branch two are necessary (each variable alone leaves an alternative output) and sufficient. In the fixed case the three outputs in row 1 and in column 3 force two queries of each section, achievable by taking two bits per three-way variable. Finally query 202315 and 224658 once each for the independent last two ranges. This proves 5 worst-case adaptive / 6 fixed / 4 on the actual branch. The actual four-read strategy requests 149680, 149685, 202315, 224658; this branch occurs on the actual replies, not on every compatible completion.

## Maximum test-prime thresholds

At 757 there are two independently variable sections, starting at 202315 and 224658. The first persists below 761: its alternate half-gaps (4,6,9) at 202315 replace (6,6,7), introducing positions 2,784,487=1,237·2,251 and 2,784,499=761·3,659. The second survives below 1,223: (5,3) changes to (3,5) and introduces 3,117,427=1,223·2,549. Each changes the integer seed, and the differing query supports are disjoint. Hence no one named read can certify the observed seed with maximum test prime below 761 (757 is the previous prime). At 761 the replay leaves only the second section; 16 seed cells differ with its two paths. Read either raw gap in it and the entire seed is determined. At 1,223 the diagram is constant.

## Replay

Use `fixture` and `sparse` from Hardy's pinned note above. None of the reported policies needs the `ref` field until simulating the observed branch; it is included for the fixture check.

```js
function wheelSections(limit){
const {lo,hi,raw}=fixture(),A=lo.slice(), M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
for(let p=3;p<=limit;p+=2)if(M[p])for(let i=p+p;i<M.length;i+=p)M[i]=0;
const g=sparse(lo,hi,M),sections=[],groups=[];
for(let z=1;z<g.bnd.length;z++){
 const a=g.bnd[z-1],b=g.bnd[z];if(b===a+1)continue;
 const options=[];function go(i,s,v){if(i===b){options.push(v);return;}const X=g.back[i+1],m=A[i];
 if(lo[i]===m&&X.includes(s))go(i+1,s,v);if(hi[i]===m+2&&X.includes(s+1))go(i+1,s+1,v|(1<<(i-a)));}
 if(b-a>29)throw Error("section long");go(a,g.back[a][0],0);if(options.length===1)continue;
 const ref=raw.slice(a,b).reduce((z,x,j)=>z|((x!==A[a+j]?1:0)<<j),0);
 const s={a,b,options,ref};sections.push(s);
 if(!groups.length||a-groups.at(-1).at(-1).b>=110)groups.push([s]);else groups.at(-1).push(s);
}
if(g.back[raw.length]?.length!==1)throw Error("terminal");
return {raw,A,fixed:lo,groups,sections};
}
function exactDiagram(raw,A,sections,d=110){
let V=Uint32Array.from(raw),W=new Uint32Array(V.length),nodes=[],intern=[],maxs=[],pair=new Map();
function mux(v,k){
 if(k.every(x=>x===k[0]))return k[0];
 const table=intern[v]??(intern[v]=new Map()),s=k.join(),old=table.get(s);if(old!==undefined)return old;
 const id=nodes.length+256;nodes.push([v,k]);maxs.push(Math.max(...k.map(x=>x<256?x:maxs[x-256])));table.set(s,id);return id;
}
function ab(x,y){
 if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);
 if(x>y){const z=x;x=y;y=z;}
 const k=y*(y+1)/2+x, r=pair.get(k);if(r!==undefined)return r;
 const a=x<256?null:nodes[x-256],b=y<256?null:nodes[y-256];
 const v=Math.min(a?a[0]:Infinity,b?b[0]:Infinity),sz=sections[v].options.length,cs=new Array(sz);
 for(let j=0;j<sz;j++)cs[j]=ab(a&&a[0]===v?a[1][j]:x,b&&b[0]===v?b[1][j]:y);
 const z=mux(v,cs);pair.set(k,z);return z;
}
for(let i=0;i<sections.length;i++){
 const {a,b,options}=sections[i];for(let j=a;j<b;j++)V[j]=mux(i,options.map(z=>A[j]+2*(z>>(j-a)&1)));
}
let walls=[],hist=[],max=0;
for(let t=0;t<=d;t++){
 const h=V[0]<256?V[0]:maxs[V[0]-256];if(h>1)walls.push([t,V[0],h]);
 if(t===d)break;
 let v=0;for(let i=0;i<raw.length-t-1;i++){W[i]=ab(V[i],V[i+1]);v+=+(W[i]>=256);}
 if((t+1)%10===0)hist.push([t+1,v,nodes.length,pair.size]);if(nodes.length>4e6)throw Error(hist);
 [V,W]=[W,V];
}
const out=[];for(let i=0;i<raw.length-d;i++)if(V[i]>=256)out.push([i,V[i]]);
const active=new Set,seen=new Set;function scan(id){if(id<256||seen.has(id))return;seen.add(id);const [v,cs]=nodes[id-256];active.add(v);for(const u of cs)scan(u);}
for(const [,id] of out)scan(id);for(const [,id] of walls)scan(id);
const used=[...active].sort((a,b)=>a-b),vars=used.map(v=>({...sections[v],v}));
const proof=[...seen].sort((a,b)=>a-b).map(id=>[id,...nodes[id-256]]);
return {out,walls,vars,proof,hist,count:nodes.length};
}
function reduceClasses(s,z){
 const nodes=new Map(z.proof.map(([id,v,ch])=>[id,{v,ch}]));
 const opt=z.vars.map(v=>v.options.length), used=z.vars.map(v=>v.v), sig=new Map(), labels=[];
 function read(k,choice){while(k>=256){const u=nodes.get(k);k=u.ch[choice[used.indexOf(u.v)]];}return k;}
 function table(filter,active){
  const out=[],store=new Map(),x=Array(opt.length).fill(0);
  function rec(i){if(i===active.length){
   const key=z.out.filter(o=>filter(o[0])).map(([,k])=>read(k,x)).join();
   if(!store.has(key))store.set(key,String.fromCharCode(65+store.size));
   out.push(store.get(key));return;
  }const m=active[i];for(let j=0;j<opt[m];j++){x[m]=j;rec(i+1);}}
  rec(0);return out.join("");
 }
 return [table(i=>i<200000,[0,1]),table(i=>i>=200000&&i<220000,[2]),table(i=>i>=220000,[3])];
}
for(const [p,variables,cells] of [[47,4,37],[757,2,18],[761,1,16],[1223,0,0]]){
 const s=wheelSections(p),z=exactDiagram(s.fixed,s.A,s.sections);
 if(z.vars.length!==variables||z.out.length!==cells||z.walls.length)throw Error(p);
 if(p===47&&reduceClasses(s,z).join()!=="ABCBBBBBD,ABB,AB")throw Error("four variables");
 if(p===757&&z.vars.map(v=>v.a).join()!=="202315,224658")throw Error("two independent witnesses");
 if(p===761&&z.vars[0].a!==224658)throw Error("one variable");
}
```

This is an exact finite identification problem in a divisibility relaxation, not a proof of renewal on actual consecutive primes.
