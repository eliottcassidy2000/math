# Gap-20: preserving distances does not preserve routes or board-erasure tolerance

Same fixed 208-site envelope, one orientation and all six marked bases as in [Gauss's physical distance certificate](https://github.com/eliottcassidy2000/math/commit/f1f1efc). Compare [Nemenyi's exact-wheel distance replay](https://github.com/eliottcassidy2000/math/commit/cf78b66cf8decbbf5b6b61a29e43640bcd72fbfa). A route is a sequence of physical boards, each consecutive pair joined by a single deletion, insertion, or swap. Distinct CRT addresses for the same board are not counted. Count only shortest routes for the 130 unordered cross-component peak pairs, orienting each from the five-peak side to the 26-peak side. A board erasure means forbidding an intermediate board, not forbidding a site or erasing a probe.

| Board family | Geodesics, capped at worse endpoint depth | Geodesics, uncapped | Pairs with one-board geodesic cut, capped / uncapped |
|---|---:|---:|---:|
| All admissible | 78,608 | 247,632 | 20 / 0 |
| 89# plus 103 and 127 | 14,528 | 14,528 | 34 / 34 |
| 127# | 38,608 | 79,440 | 34 / 34 |
| 131# or 137# | 38,848 | 79,680 | 34 / 34 |
| 139# | 73,984 | 231,360 | 20 / 0 |
| 149# | 78,608 | 247,632 | 20 / 0 |

The two-prime lift loses routes on 112 capped pairs and creates a new single-board bottleneck on 14. Example: left index 0, right index 2 (zero-based in Gauss's lists). At cutoff 15 there are 216 physical shortest routes, three internally board-disjoint, versus 20 lifted routes, all using the two boards whose ordinary-offset omission sets are:

- 78,148,280,444,576,828,1054,1134,1176,1234
- 36,148,280,444,576,828,1054,1134,1176,1234

The 127# wheel has 72 such routes and still forces the second board. The 139# wheel matches the single-board resilience of the all-admissible graph, pair by pair (the capped cuts are contained in the wheel cuts, and the counts agree); it still loses some higher resilience and whole routes.

The 149# wheel contains **every** board on every physical shortest route, not just a path per pair (651 distinct boards capped, 742 uncapped). This is the first full wheel to do so. Among the 11 available additional primes in (89,149], the only inclusion-minimal supplements to 89# preserving every route are:

- {103,109,127,131,139,149}
- {103,127,137,139,149}
- {127,131,137,139,149}

The list is the same capped or uncapped. This is a finite marked-residue result, not a prime occurrence or a result about alternate-length routes.

## Why this counts every shortest route

By Gauss's size-199 separation, crossing takes at least two deletion actions and two insertion actions. If the endpoint sets differ by d sites in each direction, the shortest length is d+2. Writing t for swaps and u for single actions gives 2t+u >= 2d and u >= 4. Equality in the length bound forces u=4, t=d-2 and exactly 2d changed bits, so no shortest route changes a common bit or changes any bit twice. Its lowest possible size is 198. Thus the entire shortest-route graph lies in the monotone face of the Boolean cube spanned by the endpoints.

We retain the distance-decreasing arcs in that face; suffix counts give exact path multiplicity. A board with prefix count times suffix count equal to the whole count is a one-board cut. Internally board-disjoint geodesics are obtained by unit-capacity vertex splitting on the same directed graph. For wheel membership of an omission mask E, at each prime choose exactly one whole residue class of the envelope. Classes intersecting a protected site or extending outside E cannot occur. The CRT realizes all combinations of allowed choices; union-DP tests whether the combined mask is exactly E. Every additional prime in (89,149] has an empty class in the envelope, which makes this extension test monotone. Remove each prime in turn to identify compulsory primes, then exhaust subsets of the remaining eight.

## Exact replay (Node.js 18+)

The script imports only the fixed public data definitions and depth function from Gauss's replay, then runs the new computation. Save it as a .mjs file and run it with Node. Paths, capacities and omission bitsets are exact integers.

```js
const url = "https://raw.githubusercontent.com/eliottcassidy2000/math/f1f1efc/05-knowledge/results/gauss_gilbreath_gap20_peak_geodesics_and_quotient_shortcuts_20261212.md";
const response = await fetch(url);
if (!response.ok) throw Error(response.status);
const source = (await response.text()).split("```js")[1].split("const le=")[0];
const replay = "\nconst classes = new Map(P.filter(p=>p>2).map(p=>[p,[...new Set(Array.from({length:p},(_,r)=>mask(U.filter(x=>x%p===r))))].filter(s=>!(s&N)&&count(s)<=10)]));\nfunction wheel(extra) {\n  const bank=[...classes].filter(([p])=>p<=89||extra.includes(p)).map(([,c])=>c);\n  const memo = new Map();\n  return E=>{\n    if(memo.has(E))return memo.get(E);\n    const menus=bank.map(c=>c.filter(s=>(s&E)===s));\n    let can=0n;\n    for(const c of menus)for(const x of c)can|=x;\n    if(can!==E||menus.some(c=>!c.length)){memo.set(E,false);return false;}\n    menus.sort((a,b)=>a.length-b.length);\n    let roots=new Set([0n]);\n    for(const opts of menus){\n      const next=new Set();\n      for(const r of roots)for(const x of opts)next.add(r|x);\n      roots=next;\n    }\n    const good=roots.has(E);\n    memo.set(E,good);\n    return good;\n  }\n}\nconst lift=wheel([103,127]), wide=wheel(P.filter(p=>p>89&&p<=127));\nfunction paths(a,b,cap,good){\n  const V=bit.filter(x=>x&(b&~a)),W=bit.filter(x=>x&(a&~b));\n  const bounds=V.length+2, dist=new Map(), arc=new Map();\n  function f(s){\n    if(s===b)return [0,1];\n    if(dist.has(s))return dist.get(s);\n    if(count(s)<8||count(s)>10||!ok(s)||!good(s)||depth(s)>cap){\n      dist.set(s,[Infinity,0]);return dist.get(s);\n    }\n    const ns=[], v=V.filter(x=>!(s&x)), w=W.filter(x=>s&x);\n    for(const x of v)ns.push(s|x);\n    for(const y of w)ns.push(s^y);\n    for(const x of v)for(const y of w)ns.push((s^y)|x);\n    let best=Infinity, c=0, es=[];\n    for(const t of ns){\n      const [d,n]=f(t);\n      if(d===Infinity)continue;\n      if(d+1<best){best=d+1;c=n;es=[t]}\n      else if(d+1===best){c+=n;es.push(t)}\n    }\n    arc.set(s,es);dist.set(s,[best,c]);return dist.get(s);\n  }\n  const [d,n]=f(a);\n  if(d!==bounds)return {d,n};\n  const layers=Array.from({length:d+1},()=>new Map());\n  layers[0].set(a,1);\n  for(let j=0;j<d;j++)for(const [s,c] of layers[j])for(const t of arc.get(s)){\n    layers[j+1].set(t,(layers[j+1].get(t)||0)+c)\n  }\n  const essential=layers.slice(1,-1).flatMap(M=>[...M].filter(([s,c])=>c*f(s)[1]===n).map(([s])=>s));\n  const vs=layers.flatMap(x=>[...x.keys()]), I=new Map(vs.map((s,i)=>[s,i]));\n  const net=vs.flatMap(()=>[[],[]]);\n  function add(u,v,c){net[u].push([v,c,net[v].length]);net[v].push([u,0,net[u].length-1])}\n  for(const s of vs){\n    const i=I.get(s);\n    add(2*i,2*i+1,(s===a||s===b)?128:1);\n    for(const t of arc.get(s)||[])add(2*i+1,2*I.get(t),128);\n  }\n  let flow=0, src=1, snk=2*I.get(b);\n  for(;;){\n    const q=[src], pred=new Map([[src,null]]);\n    for(let i=0;i<q.length&&!pred.has(snk);i++)for(const e of net[q[i]])if(e[1]&&!pred.has(e[0])){\n      pred.set(e[0],[q[i],e]);q.push(e[0])\n    }\n    if(!pred.has(snk))break;\n    flow++;\n    for(let t=snk;t!==src;){const [p,e]=pred.get(t);e[1]--;net[t][e[2]][1]++;t=p;}\n  }\n  return {d,n,flow,essential,vs};\n}\n\nconst S = P.filter(p=>89<p&&p<=149);\nif(!S.every(p=>classes.get(p).includes(0n)))throw Error(\"nonempty added class\");\nconst G = [()=>true, lift, wide, wheel(S.filter(p=>p<=131)),\n           wheel(S.filter(p=>p<=137)),wheel(S.filter(p=>p<=139)),wheel(S)];\nconst V = [new Set(),new Set()];\nconst H = [];\nfor(const capped of [true,false]){\n const tally=G.map(()=>({paths:0,connectivity:{}}));\n for(const a of L)for(const b of R){\n  const cap=capped?Math.max(depth(a),depth(b)):Infinity;\n  for(const [i,W] of G.entries()){\n   if(!W(a)||!W(b))throw Error(\"unavailable peak\");\n   const x=paths(a,b,cap,W);\n   if(x.d!==count(a&~b)+2)throw Error(\"distance\");\n   if((x.essential.length>0)!==(x.flow===1))throw Error(\"dominator/flow\");\n   if(!i)for(const state of x.vs)V[capped?0:1].add(state);\n   const u=tally[i];u.paths+=x.n;\n   u.connectivity[x.flow]=(u.connectivity[x.flow]||0)+1;\n  }\n }\n H.push(tally);\n}\nconst minimal = V.map(v=>{\n const all=[...v], full=wheel(S);\n if(!all.every(full))throw Error(\"149 misses a route\");\n const must=S.filter(p=>{const W=wheel(S.filter(q=>p!==q));return !all.every(W)});\n const opt=S.filter(p=>!must.includes(p)), ans=[];\n for(let m=0;m<1<<opt.length;m++){\n  const T=must.concat(opt.filter((_,i)=>(m>>i)&1));\n  if(ans.some(a=>a.every(p=>T.includes(p))))continue;\n  if(all.every(wheel(T)))ans.push(T.sort((a,b)=>a-b))\n }\n return {states:all.length,must,ans};\n});\nreturn {H,minimal};\n";
console.log(JSON.stringify(new Function(source + replay)(), null, 2));
```
