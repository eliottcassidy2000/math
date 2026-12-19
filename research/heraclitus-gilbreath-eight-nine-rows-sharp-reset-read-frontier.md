# Exact raw reset-bit frontier with eight or nine measured rows

December 19, 2026. Starting from [Paley's exact no-new-read reset at depth 81](https://github.com/eliottcassidy2000/math/blob/9065924e620c08d8fe5e2f52625ca62206711c92/research/gilbreath-global-reset-frontier-seven-eight-nine-rows.md), allow individually addressed bits of an off-wall integer cell anywhere in the finite 8,192-half-gap panel. The cap, source colors modulo 8 and chosen wall-startup certificate remain fixed. The latter uses only early inputs and already certifies the wall through at least depth 83; for instance take the published [eight-row or nine-row startup](https://github.com/eliottcassidy2000/math/blob/5695511095d6c09910163c0a72082214424508c0/research/riemann-gilbreath-eight-color-rows-three-shared-bits.md). The reset costs below do not charge for this startup. The off-wall upper scan itself can omit all the startup queries; the lower witnesses agree with them, since their edits begin after append 100.

| Target binary row | Extra bits after eight full off-wall color rows | After nine rows |
|---|---:|---:|
| 81 | 0 | 0 |
| 80 | 2 | 2 |
| 76–79 | 3 | 2 |
| 74–75 | 5 | 3 |

The upper banks all read the second binary digit. Write a location as (append, depth). At depth 80 use `{(4267,80),(4450,80)}`. To get depth 76 with nine base rows use `{(4265,78),(4448,78)}`; with eight rows add `(491,79)`. For depth 74, add `(189,36)` in both cases, and also `(181,75)` in the eight-row case. A read may use a later-depth cell to certify an earlier binary row; this table prices full-panel reconstruction, not online certification within the target row. The code marks every depth reached with a nonbinary off-wall cell on each exact-diagonal history and ORs depth flags when histories merge. Only flags still reachable after the entire panel contribute to a failure.

For the lower bounds, exact full-panel witnesses isolate the following independent append intervals. Every cell above depth 83 agrees too, since the respective whole off-wall rows already agree there and subsequent off-wall evolution is deterministic.

| Inputs respected | Disagreement interval | A nonbinary depth |
|---|---:|---:|
| eight rows | 486–508 | 79 |
| nine rows | 4259–4288 | 80 |
| nine rows | 4434–4490 | 80 |
| nine rows | 153–213 | 75 |

The first three disjoint intervals force three reads at depth 79 for eight rows, and the two depth-80 witnesses force two reads there for both baselines. With nine rows the fourth interval forces the third read at depth 75. For **eight** rows the early region needs **two** reads on its own: restrict to histories agreeing exactly with the true source through append 100 and rejoining the depth-83 integer diagonal at append 225. Keep only those that are nonbinary at depth 75 at one of appends 181, 211 and 212. There are exact bad rejoiners. Backward reachability tags every state on a path to such a rejoiner. At each append and off-wall depth, intersect the bit discrepancies over all those states; the intersection is empty at every cell. So no single addressed raw bit handles the whole early class, even allowing digits above the originally supplied mod-8 colors. These histories can differ only in appends 101–224, disjoint from the later three intervals, giving five reads in total. No parity digit could help; source residues already fix the parity of every iterated absolute difference. All the chosen bad events concern exact finite tapes, not alternate prime gaps. By binary propagation, a lower bound at a depth holds for earlier depths too. The table does not price multi-cell linear combinations or a proof of the infinite conjecture.

## Exact replay (JavaScript)

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



function hotDepths(C,reads,lo=66,hi=82) {
 const byN=new Map();
 for(const [n,r,b] of reads){if(!byN.has(n))byN.set(n,[]);byN.get(n).push([r,b]);}
 let S=[{d:[],m:0}], seen=0;
 for(let n=1;n<=8192;n++) {
  const a=T[n], ns=new Map();
  for(const s of S)for(let u=a[0]%8||8;u<=36;u+=8){
   const f=di(s.d,u);
   if(f.some((z,j)=>j>0&&j<=C&&n!==j+1&&((z-a[j])&7)))continue;
   if((byN.get(n)??[]).some(([r,b])=>(f[r]^a[r])&(1<<b)))continue;
   let m=s.m;for(let r=lo;r<=hi&&r<n-1;r++)if(f[r]>1)m|=1<<(r-lo);
   const key=code(f), t=ns.get(key);if(t)t.m|=m;else ns.set(key,{d:f,m});
   seen|=m;
  }
  S=[...ns.values()];if(!S.length)throw Error("actual history disappeared");
 }
 const live=S.reduce((u,s)=>u|s.m,0), decode=k=>Array.from({length:hi-lo+1},(_,i)=>lo+i).filter((_,i)=>k&(1<<i));
 return {live:decode(live),seen:decode(seen)};
}

function literal(edits,R){
 let a=A.slice(),b=A.slice(),lo=Infinity,hi=-Infinity, maxes=[];
 for(const [i,u] of edits){if(u<1||u>36||(u-b[i])%8)throw Error("edit");b[i]=u;}
 for(let r=0;r<=83;r++){
  let h=[];
  for(let i=0;i<a.length;i++)if(a[i]!==b[i]){
   if(r<=R&&(r===0||i!==0)&&((a[i]^b[i])&7))throw Error("color");
   lo=Math.min(lo,r+i+1);hi=Math.max(hi,r+i+1);
   if(b[i]>1&&r>=76)h.push([i+r+1,b[i]]);
  }
  if(r>=76)maxes.push([r,h]);if(r===83){if(h.length||a.some((x,i)=>x!==b[i]))throw Error("not merged");break;}
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 }
 return {lo,hi,maxes};
}function shared(C,start,end,targets){
 const read=new Map(targets.map(([n,r])=>[n,r]));let layers=[],arcs=[],live=[{d:T[start-1],bad:false}];
 for(let n=start;n<=end;n++){
  const a=T[n],map=new Map(),ns=[],E=[];
  for(let i=0;i<live.length;i++){
   const {d,bad}=live[i];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=di(d,u);if(f.some((z,j)=>j&&j<=C&&n!==j+1&&((z-a[j])&7)))continue;
    const b=bad||(read.has(n)&&f[read.get(n)]>1),key=code(f)+"|"+Number(b);
    if(!map.has(key)){map.set(key,ns.length);ns.push({d:f,bad:b});}
    if(n>=start)E.push([i,map.get(key)]);
   }
  }
  live=ns;if(n>=start){layers.push(live);arcs.push(E);}
 }
 let low=new Set(live.flatMap((s,i)=>s.bad&&s.d.every((v,j)=>v===T[end][j])?[i]:[]));const can=[]; if(!low.size)throw Error('no exact rejoin');
 const pop=x=>{let p=0;for(;x;x&=x-1)p++;return p};
 for(let n=end;n>=start;n--){
  if(!low.size)break;const a=T[n],layer=layers[n-start];
  for(let r=1;r<Math.min(84,n-1);r++){
   let diff=63;for(const i of low)diff&=layer[i].d[r]^a[r];
   for(let b=1;b<=5;b++)if(diff&(1<<b))can.push([n,r,b,a[r]]);
  }
  low=new Set(arcs[n-start].filter(([,i])=>low.has(i)).map(([i])=>i));
 }
 return can.sort((x,y)=>x[0]-y[0]||x[1]-y[1]||x[2]-y[2]);
}
const A2=[[4267,80,1],[4450,80,1]], B2=[[4265,78,1],[4448,78,1]],
      B3=[[491,79,1],...B2], C3=[[189,36,1],...B2],
      C5=[[181,75,1],[189,36,1],...B3];
const cases=[[8,A2,80],[9,A2,80],[8,B3,76],[9,B2,76],[8,C5,74],[9,C3,74]];
for(const [c,b,r] of cases)if(hotDepths(c,b,r,r).live.length)throw Error("upper row "+r+" / "+c);
const E=[[[485,35],[486,12],[487,14],[490,17],[491,18],[492,27],[493,9],[494,19],[495,21],[496,9],[497,30],[498,21],[500,13],[501,15],[504,11],[505,12]],[[4258,35]],[[4433,36]],[[152,34]]];
const w=E.map((e,i)=>literal(e,i===0?8:9));
if(w.map(x=>[x.lo,x.hi].join(":")).join()!=="486:508,4259:4288,4434:4490,153:213")
   throw Error("splice-region mismatch");
for(const [i,r] of [[0,79],[1,80],[2,80],[3,75]])
 if(!w[i].maxes.find(x=>x[0]===r)?.[1].length && r!==75)throw Error("witness does not fail row "+r);
if(shared(8,101,225,[[181,75],[211,75],[212,75]]).length)throw Error("one-bit early repair");
console.log({cases,witnesses:w.map(x=>[x.lo,x.hi]),earlyOneBit:false});

```
