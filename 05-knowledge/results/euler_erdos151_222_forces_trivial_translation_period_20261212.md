# Below 225 red edges, the connected ternary board has no translation period

On the connected graph with 81 vertices and direction types 1,3,4,9,10,27,30,37, [the unrestricted red minimum currently lies in 222–225](https://github.com/eliottcassidy2000/math/blob/f5e9e48602093a2fa7c32ed1efa33206696719ae/05-knowledge/results/erdos151_connected_ternary_221_exclusion_20261212/README.md). **Any improvement on 225 must have trivial translation stabilizer.** In particular there is no 222-red palette invariant by any nonzero translation. This does not exclude 222 reds without a period.

## Exact period-27 reduction

The board's 648 edges partition into 216 pure direction lines of three edges; each line has either one or two red edges. Any nontrivial translation subgroup contains a one-dimensional line K. It cannot contain a chosen step direction since that would make a pure triangle monochromatic. For each of the 32 possible line subgroups K, every pure line orbit is free, hence has three physical lines. Every excess red edge comes from a doubled pure line, so the excess (above 216) is divisible by three. The only possible budget below 225 not ruled out already is 222, exactly two doubled orbits. There are 72 orbits of pure lines and binom(72,2)=2,556 ways to mark two.

We exhaust these 81,792 cases without relying on an unperiodized obstruction except for the already proved lower bound 222. Precompute every legal palette of a single K_(3,3,3) plane using the six possible words on each of its nine pure lines. For each named phase quotient, keep the direction and the translated position of the minority edge; using the phase alone would create false identifications. Map the local plane table to the actual line-orbit variables. If a plane projects several lines to the same orbit, require all those minority positions to agree in the same register. Fix the doubled status from the marked pair. The resulting domain has three possible minority positions per quotient line. Propagation intersects the row supports in each plane, and branching assigns one supported minority position at a time. An assignment satisfying all local planes lifts if and only if the original graph is colored, since those 36 planes contain every original triangle. No constraint on phase kernels beyond the one-dimensional period is used.

The exact replay used 2,898,520 propagation/branch nodes and found no witness. All allowed budgets below 225 are therefore necessarily aperiodic. The known 225-red examples, with a nontrivial period, attain the sharp minimum over periodic palettes.

```js

function model(r,S){
 const n=3**r,V=Array.from({length:n},(_,i)=>Array.from({length:r},(_,j)=>Math.floor(i/3**j)%3));
 const id=u=>u.reduce((s,v,j)=>s+v*3**j,0),A=V.map(v=>V.map(w=>id(v.map((x,j)=>(x+w[j])%3)))),N=V.map(v=>id(v.map(x=>(3-x)%3))),edge=Array.from({length:n},()=>new Int16Array(n).fill(-1)),EL=new Int16Array(n*S.length),EP=new Uint8Array(n*S.length),L=[],T=[];
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)edge[x][A[x][S[i]]]=edge[A[x][S[i]]][x]=n*i+x;
 EL.fill(-1);
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)if(EL[i*n+x]<0){const e=[x,A[x][S[i]],A[x][N[S[i]]]].sort((a,b)=>a-b).map(x=>i*n+x);
 e.forEach((x,j)=>{EL[x]=L.length;EP[x]=j;});L.push(e);}
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(edge[x][y]>=0)for(let z=y+1;z<n;z++)if(edge[x][z]>=0&&edge[y][z]>=0)T.push([edge[x][y],edge[x][z],edge[y][z]]);
 return {n,S,A,N,V,edge,EL,EP,L,T};
}
function tables(H){
 const l=H.L.map(t=>t.map(x=>1<<x)),T=H.T.map(t=>t.reduce((s,x)=>s|1<<x,0)),rows=Array.from({length:512},()=>[]);
 function go(i,b,c,w){
  if(i===9){for(const a of T){const v=c&a;if(!v||v===a)return;}rows[b].push(w);return;}
  const d=l[i][0]|l[i][1]|l[i][2];for(let j=0;j<3;j++){
   go(i+1,b,c|l[i][j],w|(j<<(2*i)));
   go(i+1,b|1<<i,c|(d^l[i][j]),w|(j<<(2*i)));
  }
 }
 go(0,0,0,0);return rows;
}

function searchLine(G,H,tab,limit=2){
 const {n,S,A,N,V,edge}=G, kernels=V.flatMap((v,i)=>v.find(x=>x)===1&&!S.includes(i)?[i]:[]), Praw=[];
 for(const [a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  const seen=new Uint8Array(n);
  for(let x=0;x<n;x++)if(!seen[x]){
   const p=[];for(const y of [0,b,N[b]])for(const z of [0,a,N[a]])p.push(A[x][A[y][z]]);
   for(const v of p)seen[v]=1;
   const ed=H.L.map(L=>L.map(e=>{const u=e%9,v=H.A[u][H.S[e/9|0]];return edge[p[u]][p[v]];}));
   Praw.push(ed);
  }
 }
 const results=[];
 for(const ker of kernels){
  const rep=V.map((_,x)=>Math.min(x,A[x][ker],A[x][N[ker]])), list=[...new Set(rep)], q=rep.map(k=>list.indexOf(k));
  const NL=new Int16Array(216).fill(-1),NP=new Uint8Array(216),lo=[];
  for(let i=0;i<8;i++)for(let x=0;x<27;x++)if(NL[27*i+x]<0){
    const v=list[x],u=[x,q[A[v][S[i]]],q[A[v][N[S[i]]]]].sort((a,b)=>a-b);
    u.forEach((w,j)=>{NL[27*i+w]=lo.length;NP[27*i+w]=j;});lo.push(u);
  }
  if(lo.length!==72)throw Error("line orbit count");
  const pe=e=>27*(e/81|0)+q[e%81];
  const un=new Map;for(const Ed of Praw){
   const l=Ed.map(E=>NL[pe(E[0])]), s=Ed.map(E=>E.map(e=>NP[pe(e)])), k=JSON.stringify([l,s]);
   if(!un.has(k))un.set(k,{l,s,dict:new Map()});
  }
  const P=[...un.values()],act=Array.from({length:72},()=>[]);
  P.forEach(({l},k)=>{for(const x of new Set(l))act[x].push(k);});
  function make(p,b){
   let C=p.dict.get(b);if(C!==undefined)return C;
   const rows=[],keys=new Set();
   for(const w of tab[b]){
    let Q=0,ok=true;const v=[];
    for(let j=0;j<9;j++){
     const z=p.s[j][w>>(2*j)&3];for(let i=0;i<j;i++)if(p.l[i]===p.l[j]&&v[i]!==z){ok=false;break;}
     if(!ok)break;v.push(z);Q|=1<<(3*j+z);
    }
    if(ok&&!keys.has(Q)){keys.add(Q);rows.push(Q);}
   }
   p.dict.set(b,rows);return rows;
  }
  let nodes=0,tests=0,W=null;
  function solve(mark){
   tests++;const ps=[];
   for(const p of P){let b=0;for(let j=0;j<9;j++)if(mark.includes(p.l[j]))b|=1<<j;const t=make(p,b);if(!t.length)return false;ps.push(t);}
   function go(D,pending){
    nodes++;
    while(pending.length){
     const f=pending.pop(),l=P[f].l;let key=0;
     for(let i=0;i<9;i++)key|=D[l[i]]<<(3*i);
     let s=0;for(const z of ps[f])if(!(z&~key))s|=z;if(!s)return false;
     for(let i=0;i<9;i++){const x=l[i],m=D[x]&(s>>(3*i)&7);
      if(!m)return false;
      if(m!==D[x]){D[x]=m;for(const j of act[x])if(j!==f)pending.push(j);}
     }
    }
    let a=-1,best=1e5;
    for(let j=0;j<72;j++)if(D[j]&(D[j]-1)){
     let weight=(D[j]===7?1e4:0);for(const f of act[j])weight+=ps[f].length;
     if(weight<best){best=weight;a=j;}
    }
    if(a<0){W={ker,mark,minor:D.map(d=>31-Math.clz32(d)),q};return true;}
    for(const b of [1,2,4])if(D[a]&b){const E=D.slice();E[a]=b;if(go(E,act[a].slice()))return true;}
    return false;
   }
   return go(Array(72).fill(7),Array.from({length:P.length},(_,i)=>i));
  }
  if(limit===2){
   for(let x=0;x<72&&!W;x++)for(let y=x+1;y<72&&!W;y++)solve([x,y]);
  } else if(limit===3){
   for(let x=0;x<72&&!W;x++)for(let y=x+1;y<72&&!W;y++)for(let z=y+1;z<72&&!W;z++)solve([x,y,z]);
  }
  if(W){
   const red=Array.from({length:648},(_,e)=>+(W.minor[NL[pe(e)]]===NP[pe(e)])^+W.mark.includes(NL[pe(e)]));
   if(red.reduce((a,b)=>a+b,0)!==216+3*limit||G.T.some(T=>{const s=T.reduce((a,i)=>a+red[i],0);return s===0||s===3;}))throw Error("witness verification");W.red=red.join("");
  }
  results.push({ker,nodes,tests,planes:P.length,W});
  if(W)return results;
 }
 return results;
}

const G=model(4,[1,3,4,9,10,27,30,37]),H=model(2,[1,3,4]),tab=tables(H);
if(G.T.length!==864||G.L.length!==216||tab[0].length!==21)throw Error("board");
const out=searchLine(G,H,tab);
if(out.length!==32||out.some(x=>x.W||x.tests!==2556)||out.reduce((s,x)=>s+x.nodes,0)!==2898520)
 throw Error("unexpected period search");
console.log(out.map(x=>[x.ker,x.nodes]));
```
