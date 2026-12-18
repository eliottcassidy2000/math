# At 140 progressions the named Steiner reserve cannot have a saturated clock

This closes a second case of the [140-progression inventory frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbedd5f46bcdcee3e6c6e90c920a9380f1090ae/concepts/local-update-global-read/named-31-reserve-140-remaining-inventories.md), independently of the [(47,48,45) exclusion](https://github.com/eliottcassidy2000/math/blob/732284d169b511e5069fac348d6a9efd3904f502/research/shannon-named-steiner-140-excludes-three-four-eight.md). The saturated (50,45,45) profile is absent on all three physical clock assignments. Only cyclic rotations of **(48,46,46)** and **(47,47,46)** can still attain 140. No claim of a bound below 140 follows.

## Exhaustive reduction

Let X be the saturated clock and call the successive physical clocks Y and Z (the names rotate through unit distances 1,3,5). Every maximum single-clock packing leaves a directed rainbow pentagon, and every rainbow pentagon has one fill by the [all-orders inverse](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md). Rotate physical sites by a translation so the unique step-1 edge in the X unit chart starts at zero, leaving 24 orders per physical assignment. This is a translation of the entire named reserve, not a multiplier quotient.

There can be no XXY mixed triangle: its two X edges meet as a head-head or tail-tail pair, rather than as a directed path, whereas X leaves only the directed pentagon. Per-clock uncovered-pair counts are (5,20,20), so the mixed counts are (0,10,5) for XXY, YYZ, ZZX. Each X hole independently forces **one** ZZX triangle, checked directly from the 15 physical orbit representatives. If those five triangles collide on a Z pair, reject immediately. The surviving orders number 11,8,18.

After covering all X edges and the ten forced Z pairs, **exactly 300** outside pairs remain. Their candidate rows are all physical progression triangles on Y or Z and all named YYZ triangles not meeting a covered pair. Any completion must choose exactly ten YYZ rows. Pick an uncovered edge with the fewest eligible rows and branch on its covering row. At each step increment the block counters of incident rows and their active per-edge counts when a row first becomes blocked; undo on backtrack. Selecting ten YYZ rows disables that type, and if all remaining slots must be YYZ, progressions are disabled. Leaves with no remaining pairs succeed only at the stipulated mixed count. Hence every feasible completion belongs to an exhausted branch. There is a search cap for error detection, but no order reached it.

| Physical X clock unit | Rainbow orders after forced-pair check | Exact cover nodes | Completions |
|---:|---:|---:|---:|
| 1 | 11 | 1,126,960 | 0 |
| 3 | 8 | 1,174,915 | 0 |
| 5 | 18 | 493,985 | 0 |

The six predecessor/exterior choices are not pooled across colors; one repeat of a physical edge is enough to reject an order. The same augmentation algorithm extends the previous inverse-prefix searches, but it starts here from the saturated pentagon rather than a near-maximum middle-clock fill.

## Standalone replay

The representatives refer to the same named physical reserve as in the [143 exclusion](https://github.com/eliottcassidy2000/math/blob/737f515c3659a9e96b14755b5df44952ffdcdf5c/research/heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md). Every progression row is constructed from a positive step edge and its next edge of equal step. It is generated once, since its repeated undirected distance is unique and has a fixed positive-step orientation. The code also checks a hypothetical returned witness against all 465 named pairs.

```js
const reps=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
function test140s(reps){
const N=31,M=x=>(x%31+31)%31,dist=x=>Math.min(M(x),M(-x)),D=[1,3,5];
const E=[],id=Array.from({length:N},()=>[]),es=Array.from({length:3},()=>[]),edgeBy=Array.from({length:3},()=>[]);
for(let c=0;c<3;c++)for(let i=0;i<5;i++){const d=M(D[c]*2**i);edgeBy[c][i]=[];for(let s=0;s<N;s++){let a=s,b=M(s+d),e=E.length;if(id[a][b]!==undefined)throw Error("edge already addressed");id[a][b]=id[b][a]=e;E.push({a,b,c,i,s});es[c].push(e);edgeBy[c][i][s]=e;}}
const T=reps.flatMap(v=>Array.from({length:N},(_,s)=>v.map(x=>M(x+s))));
const TE=T.map(([a,b,c])=>[id[a][b],id[b][c],id[c][a]]);
const list=E.map((_,i)=>TE.flatMap((e,j)=>e.includes(i)?[j]:[]));if(E.length!==465||T.length!==465||list.some(L=>L.length!==3))throw Error("wrong bank");
function orders(v){if(v.length===5)return[v];return [1,2,3,4].filter(j=>!v.includes(j)).flatMap(j=>orders([...v,j]));}
const L=Array.from({length:3},(_,c)=>orders([0]).flatMap(p=>Array.from({length:N},(_,start)=>{let s=start;const edges=p.map(i=>{const e=edgeBy[c][i][s];s=M(s+D[c]*2**i);return e;});if(s!==start)throw Error("wind");return {edges,p,start};})));
function fill(c,holes){
 const U=Array.from({length:5},()=>new Uint8Array(N));const q=Array.from({length:N},(_,i)=>i).find(i=>M(i*D[c])===1);
 for(const e of holes){const {b,i}=E[e];U[i][M(b*q)]=1;}
 const R=Array.from({length:N},(_,s)=>U.reduce((r,u,i)=>{let count=0;for(let j=0;j<2**i;j++)count+=u[M(s+j)];return r+(-1)**i*(2**i-count);},0));
 const mass=R.reduce((a,b)=>a+b,0)/33;
 let g=R.map(x=>(x-mass)/2);if(g.some(x=>x!==0&&x!==1))return null;
 let out=[];for(let i=4;i>=0;i--){for(let s=0;s<N;s++)if(g[s])out.push([M(D[c]*(s-2**i)),M(D[c]*s),M(D[c]*(s-2*2**i))]);
 g=g.map((x,s)=>1-U[i][s]-x-g[M(s+2**i)]);if(g.some(x=>x!==0&&x!==1))return null;}
 return out;
}


const maj=TE.map(es=>[0,1,2].find(c=>es.filter(e=>E[e].c===c).length===2));
const stats=[];let witness=null;
const K=1000000;
for(let x=0;x<3;x++){
 const y=(x+1)%3,z=(x+2)%3;
 const S=[];
 for(const b of L[x].filter(l=>l.start===0)){
  const js=b.edges.map(e=>{const l=list[e].filter(j=>maj[j]===z);if(l.length!==1)throw Error("singleton");return l[0];});
  const h=js.flatMap(j=>TE[j]).filter(e=>E[e].c===z);
  if(new Set(h).size!==h.length)continue;
  const P=fill(x,b.edges);if(P?.length!==50)throw Error("not rainbow");
  const used=new Uint8Array(465);for(const e of [...es[x],...h])used[e]=1;
  const R=[], Tm=[], incident=E.map(()=>[]);
  function add(v,m){
   const [a,b,c]=v,e=[id[a][b],id[b][c],id[c][a]];if(e.some(f=>used[f]))return;
   const j=R.length;R.push(e);Tm.push({v,m});for(const f of e)incident[f].push(j);
  }
  for(const c of [y,z])for(const e of es[c]){const {a,b}=E[e];add([a,b,M(2*b-a)],0);}
  for(let j=0;j<T.length;j++)if(maj[j]===y)add(T[j],1);
  const blocked=new Uint8Array(R.length), dm=Uint8Array.from(incident,l=>l.filter(j=>Tm[j].m).length),dp=Uint8Array.from(incident,l=>l.filter(j=>!Tm[j].m).length);
  const order=[],trail=[], E0=[...es[y],...es[z]].filter(e=>!used[e]);
  let nodes=0,ans=null,capped=false;
  function rec(n,tc){
   if(++nodes>K){capped=true;return;}
   if(!n){if(tc===10)ans=order.slice();return;}
   let e=-1,min=7;const wantM=tc<10, wantP=n/3>10-tc;
   for(const f of E0)if(!used[f]){
    const k=(wantM?dm[f]:0)+(wantP?dp[f]:0);if(!k)return;
    if(k<min){e=f;min=k;if(k===1)break;}
   }
   for(const j of incident[e])if(!blocked[j]&&(Tm[j].m?wantM:wantP)){
    const cut=trail.length;
    for(const f of R[j]){
     used[f]=1;
     for(const k of incident[f]){if(!blocked[k]++){
      const deg=Tm[k].m?dm:dp;for(const g of R[k])deg[g]--;
     }trail.push(k);}
    }
    order.push(j);rec(n-3,tc+Tm[j].m);if(ans||capped)return;order.pop();
    for(const f of R[j])used[f]=0;
    while(trail.length>cut){const k=trail.pop();if(!--blocked[k]){const deg=Tm[k].m?dm:dp;for(const g of R[k])deg[g]++;}}
   }
  }
  rec(300,0);
  S.push({p:b.p,nodes,capped,found:!!ans});
  if(ans){
   const mixed=[...js.map(j=>T[j]),...ans.filter(j=>Tm[j].m).map(j=>Tm[j].v)], all=[...P,...js.map(j=>T[j]),...ans.map(j=>Tm[j].v)];const V=new Set();
   for(const [a,b,c] of all)for(const e of [id[a][b],id[b][c],id[c][a]]){if(V.has(e))throw Error("overlap");V.add(e);}
   if(all.length!==155||V.size!==465||mixed.length!==15)throw Error("bad witness");
   witness={x,p:b.p,mixed,all};break;
  }
 }
 stats.push(S);
 if(witness)break;
}
return {stats,witness};
}
const v=test140s(reps);
if(v.witness!==null||v.stats.some(s=>s.some(o=>o.capped||o.found)))throw Error("not exhausted");
const sizes=v.stats.map(s=>[s.length,s.reduce((n,o)=>n+o.nodes,0)]);
if(JSON.stringify(sizes)!=="[[11,1126960],[8,1174915],[18,493985]]")throw Error("wrong census");
```
