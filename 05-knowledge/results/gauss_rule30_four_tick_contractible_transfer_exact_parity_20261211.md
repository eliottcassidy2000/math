# Exact parity of the four-tick Rule 30 winding transfer

[Shannon's transfer question](https://github.com/eliottcassidy2000/math/commit/0df9cb34e23cdb397e574f95946e06b07b699578) has a complete answer: **a contractible quadrangulation exists at time period four exactly at even spatial widths (w≥5)**. The sparse seam transfer has 444 states and 866 directed edges. Every cyclic strongly connected component is bipartite and contains a two-cycle, so the length spectrum is exact, not just eventual. This is a result about spatial widths at four ticks, not the separate fixed-width problem at time period twelve.

## One column at a time, retaining only crossing faces

Use the strip Z × Z/4 with six directions (0,1),(1,1),(−1,1),(0,−1),(−1,−1),(1,−1), numbered 0 through 5, so reversal adds three modulo six. A contractible square lifts to four steps with zero total horizontal and zero total vertical displacement. We enumerate all such four-step walks on the strip, require four distinct vertices, translate the leftmost visited column to zero, and quotient by cyclic starting-point change. Reverse oriented walks remain separate. There are 48 templates, eight of span two and forty of span one.

Every candidate square visiting column zero is one of the 104 translates of these templates that visit it (2·40+3·8). A local panel is a set of candidates that covers each of the 24 outgoing darts in column zero exactly once, never repeats a dart even elsewhere, and does not make a proper partial cycle in any of the nearby vertex rotations. At column zero the partial rotation is then complete: an incoming dart is the reverse of a unique outgoing dart elsewhere, and each outgoing successor is used exactly once. Thus the six entries at each of the four central vertices form a six-cycle. At an outer vertex it is safe to prune any proper closed partial cycle, since future selected faces cannot break it. These outer-vertex tests are necessary for global consistency, and no sufficiency of an isolated panel is assumed.

A seam state is the set of oriented square templates crossing that seam, with the template anchor offset relative to that seam. The directed transition from left state to right state is any such local panel. Because each face has span at most two, matching both end states across adjacent panels makes all panels agree on each face wherever it occurs. More explicitly, the columns visited by any fixed face form one integer interval, and membership is synchronized across every interior seam of that interval. Applied to a periodic sequence of panels, this argument works unchanged on the lifted infinite strip. Thus a closed walk of length w gives exactly a periodic collection of faces satisfying every dart and six-cycle condition, and conversely an actual contractible quadrangulation yields such a walk. Reduction to w≥5 introduces no identifications inside any face. At those widths a four-step walk cannot wind spatially either.

## The finite parity certificate and its consequence

Choose an uncovered central dart with the smallest live candidate list, branch over its candidates, and backtrack. Each completed panel contributes one directed edge. The replay gives 4,282 search nodes, 866 panels and 866 distinct edges. The cyclic components are:

| Components | States per component | Internal directed edges | Directed 2-cycles |
|---:|---:|---:|---:|
| 1 | 124 | 336 | 16 |
| 20 | 2 | 2 | 1 |
| 2 | 6 | 8 | 2 |

Every internal edge in each row joins opposite color classes of a two-coloring. All closed walks lie inside a single cyclic component, hence they have even length. Conversely repetition of a directed two-cycle works at every even width.

In particular this completes the deck-invariant genus formula highlighted by Shannon and [the odd-base cover work](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0). For an odd width w≥5, an index-D translation cover in which the time-wrap voltage has order r has minimum genus among deck-invariant rotations

    1+wD+D−D/r.

Indeed at base genus 1+w all faces are quadrangles. At least two wind vertically by the parity certificate and total signed face voltage zero. Each four-tick winding square has voltage ±1 in the time-wrap generator, so its lifts replace D faces by D/r. The prior [one-column odd-wrap construction](https://github.com/eliottcassidy2000/math/commit/9ba104b4dd3e71adc17fcf74a84d54ff927926eb) has exactly two. A higher-genus base cannot do better: even with no face loss its lift incurs at least D more handles than 1+wD. For even widths a contractible quadrangulation gives the minimum 1+wD. This is a constraint on deck-invariant rotations; unrestricted covers can do better.

## Exact number of labeled rotations at every width

Shannon [independently completed](https://github.com/eliottcassidy2000/math/commit/d8a26a872e95c85a86edea73f4fc0c71a88ca3e8) the parity certificate in the concurrent pass using a 528-state graph from anchored face banks. Both graphs have exactly the same cyclic components by size and internal edge count. Our seam representation also makes the absolute count read immediate: the local search produces 866 panels and 866 distinct edges, so no two panels are merged into one transition. A labeled rotation is consequently one closed walk with its starting column fixed (not a class modulo cyclic shift). The number is the trace of the w-th adjacency power.

In the large component the reciprocal characteristic polynomial det(1−xA) is

    (1+x²)^4 (1−x²)^2 (1−2x²)(1−5x²)(1−11x²+14x⁴).

The twenty 2-cycles each contribute 1−x² and both six-state components contribute 1−2x². The replay below computes the polynomials from the actual sparse walks using the integral Newton recurrence. Let α,β=(11±sqrt(65))/2. The number of labeled winding-free square rotations is zero for odd w, and for w=2n≥6 is exactly

    44 + 8(−1)^n + 6·2^n + 2·5^n + 2(α^n+β^n).

For example the first two even counts are 2,072 and 17,912 at widths six and eight. Its exponential growth per column is sqrt((11+sqrt(65))/2). The count is of oriented rotation systems in the given labeled wire graph; quotienting by translations, reflection or orientation reversal would be a different census.

## Exact replay

```js
function solve(limit=10000000){
const X=[0,1,-1,0,-1,1],Y=[1,1,1,-1,-1,-1],m=x=>(x%4+4)%4;let fs=[],seen=new Set();
for(let t=0;t<4;t++)for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++)for(let d=0;d<6;d++){
 let p=[a,b,c,d],x=0,y=t,pts=[];for(let j=0;j<4;j++){pts.push([x,y,p[j]]);x+=X[p[j]];y=m(y+Y[p[j]])}
 if(x||y!==t||p.reduce((s,z)=>s+Y[z],0)!==0||new Set(pts.map(v=>v[0]*4+v[1])).size!==4)continue;
 let lo=Math.min(...pts.map(z=>z[0]));pts.forEach(z=>z[0]-=lo);
 let key=pts.map((_,i)=>pts.slice(i).concat(pts.slice(0,i)).join()).sort()[0];if(seen.has(key))continue;seen.add(key);fs.push(pts)
}
const row=Array.from({length:24},()=>[]),occ=new Uint8Array(20),R=new Int8Array(120).fill(-1);
const A=[],want=(1<<24)-1;
for(let i=0;i<fs.length;i++){
 const face=fs[i],span=Math.max(...face.map(p=>p[0]));
 for(let b=-span;b<=0;b++){
  let f=[],m0=0,left=b<0?i*2+(-1-b):-1,right=b+span>0?i*2+(-b):-1;
  for(let j=0;j<4;j++){let [x,t,d]=face[j],nd=face[(j+1)%4][2],u=d;
   let ox=x+b,v=(ox+2)*4+t,w=(ox+X[d]+2)*4+m(t+Y[d]);
   f.push([v,u,6*w+(d+3)%6,nd]);
   if(!ox)m0|=1<<(6*t+d);
  }
  const z={f,m0,left,right};A.push(z);for(let k=0;k<24;k++)if((m0>>k)&1)row[k].push(z)
 }
}
const BC=[],BL=[],BR=[],map=new Map(),adj=[];let nodes=0,num=0,abort=false;
function id(a){let k=a.slice().sort((x,y)=>x-y).join();let i=map.get(k);if(i!==undefined)return i;i=adj.length;map.set(k,i);adj.push(new Set());return i;}
function test(z,apply){
 let j=0;for(;j<4;j++){
  const [v,u,s,t]=z.f[j];
  if((occ[v]>>u)&1)break;
  let k=t,c=1, po=s-s%6;
  while(k!==s%6&&R[po+k]!==-1){k=R[po+k];c++}
  if(k===s%6&&c!==6)break;
  occ[v]|=1<<u;R[s]=t;
 }
 if(!apply||j!==4){for(let k=0;k<j;k++){const [v,u,s]=z.f[k];occ[v]^=1<<u;R[s]=-1}}
 return j===4;
}
function undo(z){for(const [v,u,s] of z.f){occ[v]^=1<<u;R[s]=-1}}
function rec(mask){
 if(++nodes>limit){abort=true;return}
 if(mask===want){let a=id(BL),b=id(BR);adj[a].add(b);num++;return}
 let bs=null;
 for(let j=0;j<24;j++)if(!((mask>>j)&1)){
  let z=row[j].filter(a=>!(mask&a.m0)&&test(a,false));if(!z.length)return;
  if(bs===null||z.length<bs.length){bs=z;if(z.length===1)break}
 }
 for(const a of bs){if(!test(a,true))throw Error("apply");if(a.left>=0)BL.push(a.left);if(a.right>=0)BR.push(a.right);
  rec(mask|a.m0);
  if(a.left>=0)BL.pop();if(a.right>=0)BR.pop();undo(a);
  if(abort)return;
 }
}
rec(0);
let edges=adj.reduce((s,a)=>s+a.size,0);return {dict:fs.length,rows:A.length,nodes,num,abort,states:adj.length,edges,adj:adj.map(a=>[...a]),keys:[...map.keys()]};
}
function cycles(adj){
 const n=adj.length,out=new Map(),visit=(v,s,a)=>{if(a[v])return;a[v]=1;for(const w of s[v])visit(w,s,a)};
 const rev=adj.map(()=>[]);adj.forEach((l,v)=>l.forEach(w=>rev[w].push(v)));
 const used=new Set();let non=0,total=0;
 for(let v=0;v<n;v++){
  if(used.has(v))continue;const A=new Uint8Array(n),B=new Uint8Array(n);visit(v,adj,A);visit(v,rev,B);
  const C=[];for(let j=0;j<n;j++)if(A[j]&&B[j]){C.push(j);used.add(j)}
  if(C.length===1&&!adj[v].includes(v))continue;
  const cs=new Set(C), color=new Map([[v,0]]),st=[v];let bad=0,E=0,pair=0;
  for(let x of st)for(let j of adj[x])if(cs.has(j)){
   E++;if(adj[j].includes(x))pair++;let z=color.get(j);if(z===undefined){color.set(j,1-color.get(x));st.push(j)}else if(z===color.get(x))bad++;
  }
  if(bad)non++;total++;
  const k=[C.length,E,bad,pair].join();out.set(k,(out.get(k)||0)+1)
 }
 return {total,non,types:[...out]}
}
const x=solve();
const s=cycles(x.adj);
const check=(c)=>{if(!c)throw Error("certificate changed")};
check(!x.abort&&x.dict===48&&x.rows===104&&x.nodes===4282&&x.num===866&&x.states===444&&x.edges===866);
check(s.total===23&&s.non===0&&JSON.stringify(s.types)===JSON.stringify([["124,336,0,32",1],["2,2,0,2",20],["6,8,0,4",2]]));
console.log(s);
```

```js
function cyclicCount(adj){
 const n=adj.length,seen=(v)=>{const a=new Set([v]),s=[v];for(const j of s)for(const w of adj[j])if(!a.has(w)){a.add(w);s.push(w)}return a};
 const all=[],used=new Set();for(let v=0;v<n;v++){if(used.has(v))continue;const C=[...seen(v)].filter(u=>seen(u).has(v));C.forEach(u=>used.add(u));if(C.length>1||adj[v].includes(v))all.push(C);}
 return all.map(C=>{
 const map=new Map(C.map((v,i)=>[v,i])),N=C.length,s=C.map(v=>adj[v].filter(w=>map.has(w)).map(w=>map.get(w)));
 const T=Array(N+1).fill(0n);
 for(let i=0;i<N;i++){let X=Array(N).fill(0n);X[i]=1n;for(let k=1;k<=N;k++){let Y=Array(N).fill(0n);for(let j=0;j<N;j++)for(const q of s[j])Y[q]+=X[j];X=Y;T[k]+=Y[i]}}
 const P=[1n];for(let k=1;k<=N;k++){let sum=0n;for(let j=1;j<=k;j++)sum+=T[j]*P[k-j];if(sum%BigInt(k))throw Error("Newton");P.push(-sum/BigInt(k))}
 while(P.at(-1)===0n)P.pop();
 return [N,P.map(String).join()];
 });
}
const poly=cyclicCount(x.adj);
for(const [n,p] of poly)check(p===({2:'1,0,-1',6:'1,0,-2',124:'1,0,-16,0,64,0,8,0,-306,0,104,0,556,0,-168,0,-455,0,72,0,140'}[n]));
```
