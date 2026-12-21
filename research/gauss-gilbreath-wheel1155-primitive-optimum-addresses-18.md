# The exact address of a span-18 optimal primitive packing

In the same wheel-1155 fourth-row model with start phase 527 and half-gap span 625 as [Euler’s primitive calculation](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md), distinguish an interval packing (only primitive endpoints) from a raw-alternative packing (each interval also carries its full alternative list). Neither count includes different ordinary-gap connectors that yield the same packing.

| Cutoff | Maximum product | Interval packings | Raw-alternative packings | Factors in every raw-alternative packing |
|---:|---:|---:|---:|---|
| 12 | 32,768 | 72 | 72 | 15 binary |
| 15 | 1,990,656 | 64 | 64 | 13 binary, 5 ternary |
| 18 | 84,934,656 | **768** | **2,304** | 16 binary, 4 ternary, 2 quaternary |

At cutoff 18 there are twelve compulsory intervals, including **both** quaternary pieces, 277–295 and 382–400. The complete list of mandatory intervals is
```
112–130 172–187 187–205 235–250 277–295 340–355
382–400 403–415 427–445 445–460 592–610 613–625
```

The nine independent choices are the lines below; the plus indicates choosing both intervals:
```
30–46 | 30–42
70–82 + 88–100 | 70–82 + 82–100 | 70–85 + 88–100
207–213 | 205–217
217–232 | 217–235
312–318 | 310–322
417–423 | 415–427
508–520 | 502–520
532–547 | 532–550
550–562 | 550–565
```
Every simultaneous choice occurs. This gives 3·2^8 addresses, not just a list of individually available sites.

The fixed interval 112–130 has two raw-alternative lists: `32454,54234` and `35334,53334`. Independently, the same two lists are available at 532–550 whenever that interval is selected. No other raw-alternative list varies within a fixed interval packing. Thus 384 interval packings have two lifts each and 384 have four. Forgetting the interval marks before passing to the full state would conflate the conditional bit with the permanent one.

## Counting method

Start with the exact finite marked-state DAG from Euler’s pinned replay. Add edges for primitive groups and give them weights equal to their number of alternatives; one-gap edges have weight one. First compute the optimal suffix product at every state. Discard any edge whose weight times its destination's suffix product is not the state's optimum. In the remaining acyclic graph, read a primitive edge as its endpoints and raw-alternative list, and an ordinary edge as the empty word. Take the union of word languages at each state, using a shared trie, to count distinct packings rather than all connector paths. Then forget the raw lists, grouping the same endpoint words together.

Given the union of the possible intervals, the optional intervals fall into components of strict overlap. The product of the sizes of the observed local catalogs is the observed global cardinality, so every combination occurs: the restriction to a tuple of local catalogs is injective and the two finite sets have equal size. The raw lifts use the same argument: the enumeration confirms 2^k distinct tuples using exactly k binary list choices in each endpoint fiber, for k=1 or 2.

Nothing here changes the cutoff, or establishes adjacency of consecutive primes. All counts are exact in the named wheel frame.

## Replay

Append this to Euler’s pinned JS replay linked above.
~~~js

function inventory(K,full){
 const G=new Map(), Q=new Map();
 for(const x of P)if(x.to-x.from<=K){
  let i=id.get(x.start.join());if(!G.has(i))G.set(i,[]);
  const name=[x.from,x.to].join("-")+(full?":"+x.paths.join(","):"");
  Q.set(name,x.paths.length);
  G.get(i).push([id.get(x.end.join()),BigInt(x.paths.length),name]);
 }
 const v=new Map(),e=new Map(),starts=new Set();
 function visit(p,E,k){
 if(k===4){starts.add(id.get([p,...E].join()));return;}
 for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));visit(q,A,k+1);}
 }visit(527,[],0);
 function val(i){
 if(v.has(i))return v.get(i);
 const s=span(S[i][0]);
 let best=0n,keep=[];
 if(s===625)best=1n;
 if(s<625){
  const aa=[...T[i].flat().filter(j=>span(S[j][0])===s+S[j][1]).map(j=>[j,1n,""]),...(G.get(i)||[])];
  for(const edge of aa){const [j,c]=edge,m=c*val(j);if(m===0n)continue;if(m>best){best=m;keep=[];}if(m===best)keep.push(edge);}
 }
 v.set(i,best);e.set(i,keep);return best;
 }
 let best=0n;for(const i of starts){const a=val(i);if(a>best)best=a;}
 const nodes=[],ix=new Map(),u=new Map(),seen=new Map();
 function intern(end,children){
  const key=JSON.stringify([end,Array.from(children).sort((a,b)=>a[0].localeCompare(b[0]))]);
  if(!ix.has(key)){ix.set(key,nodes.length);nodes.push([end,children]);}
  return ix.get(key);
 }
 const zero=intern(false,new Map()),one=intern(true,new Map());
 function union(a,b){
  if(a===b||b===zero)return a;if(a===zero)return b;
  let key=Math.min(a,b)+":"+Math.max(a,b);if(u.has(key))return u.get(key);
  let [x,c]=nodes[a],[y,d]=nodes[b],m=new Map(c);
  for(const [s,j] of d)m.set(s,union(m.get(s)??zero,j));
  const z=intern(x||y,m);u.set(key,z);return z;
 }
 function lang(i){
  if(seen.has(i))return seen.get(i);
  let a=span(S[i][0])===625?one:zero;
  for(const [j,,token] of e.get(i)){const b=lang(j);a=union(a,token?intern(false,new Map([[token,b]])):b);}
  seen.set(i,a);return a;
 }
 let root=zero;
 for(const i of starts)if(v.get(i)===best)root=union(root,lang(i));
 const dp=new Map();
 function stats(a){
  if(dp.has(a))return dp.get(a);
  const [end,cs]=nodes[a];let count=BigInt(end),freq=new Map(),types=new Map(end?[["0,0,0",1n]]:[]);
  for(const [s,j] of cs){
   const child=stats(j); count+=child.count;freq.set(s,(freq.get(s)??0n)+child.count);
   for(const [p,n] of child.freq)freq.set(p,(freq.get(p)??0n)+n);
   for(const [p,n] of child.types){let t=p.split(",").map(Number);t[Q.get(s)-2]++;const k=t.join();types.set(k,(types.get(k)??0n)+n);}
  }
  let r={count,freq,types};dp.set(a,r);return r;
 }

 const z=stats(root), detailed=[];
 function dump(a,A){const [end,cs]=nodes[a];if(end)detailed.push(A);for(const [s,i] of cs)dump(i,[...A,s]);}
 dump(root,[]); return detailed;
}

const assert=x=>{if(!x)throw Error("packing inventory");};
for(const [K,n,p] of [[12,72,72],[15,64,64],[18,2304,768]]){
 const all=inventory(K,true), C=new Map();
 for(const a of all){
  const k=a.map(s=>s.split(":")[0]).join(",");
  if(!C.has(k))C.set(k,[]); C.get(k).push(a);
 }
 assert(all.length===n&&C.size===p);
 for(const [k,a] of C)assert(a.length===(K<18?1:k.split(",").includes("532-550")?4:2));
 const A=[...C.keys()].map(k=>k.split(",")),w=[...new Set(A.flat())];
 const F=w.filter(x=>A.every(y=>y.includes(x)));
 const U=w.filter(x=>!F.includes(x)).map(x=>x.split("-").map(Number))
          .sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 let D=[];
 for(const t of U){
  let c=D[D.length-1];
  if(!c||t[0]>=Math.max(...c.map(x=>x[1])))D.push([t]);else c.push(t);
 }
 const V=D.map(c=>new Set(A.map(b=>c.map(t=>t.join("-")).filter(t=>b.includes(t)).join(","))));
 assert(V.reduce((a,b)=>a*b.size,1)===p);
 if(K===18){
  assert(F.length===12&&V.map(v=>v.size).join()==="2,3,2,2,2,2,2,2,2");
  for(const a of C.values()){
   const diff=a[0].map((t,i)=>new Set(a.map(u=>u[i]))).filter(u=>u.size!==1);
   assert(diff.every(v=>[...v].sort().join("|").match(/^(112-130|532-550):32454,54234\|\1:35334,53334$/)));
   assert(2**diff.length===a.length);
  }
 }
}

~~~
