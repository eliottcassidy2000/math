# Both one-hole layouts of the 27-cell Moore negative core are impossible

This continues the [one-hole wing-path classification](https://github.com/eliottcassidy2000/math/blob/27048feb936452232e2f490185cc79188cbfc609/research/moore57-negative-core27-one-hole-wing-path.md) and the [full-rectangle exclusion](https://github.com/eliottcassidy2000/math/blob/72fc229583741a1478d89a8d46dcbbe974c2bb28/research/moore57-27-negative-core-cannot-fill-heavy-rectangle.md). Assume a hypothetical degree-57 Moore graph and a 397-coclique in an edge grid, with exactly 27 nine-contact core cells. There are five heavy lines on each axis. We rule out exactly one hole in their intersection. Therefore this core size would have to have **two holes** (at most two sites can be outside each heavy strip, so at least 23 of the 27 lie inside both). This is not an exclusion of 27 generally.

## The coordinate and radius-two certificate

Use Q={0,…,4}² without (0,0) for the 24 interior sites. A row or column shared by two core sites forbids distance one or two between them within the core. Degree minima are four, plus one per axis whose line is outside the heavy strip. There are two layouts up to the line symmetries and transpose, as in the cited wing-path classification:

1. **Corner in the middle:** x=(5,5), y=(6,0), z=(0,6), with xy,xz forced. The degree sequence on the three exterior sites is 6,5,5. Let X,Y,Z denote their other neighbors, of sizes 4,4,4. The x-ball reaches all 26 other core vertices already at the degree minima. Every interior X vertex has degree exactly four, each leftover W vertex has one X neighbor, and the three banks are disjoint transversals on their occupied lines. X avoids row and column zero, so normalize it to the diagonal of the inner 4×4. The y-ball excludes exactly the four sites on column zero; the lower count 5+5+4·3=22 exhausts all the other sites. Thus all Y have degree four. The same argument for z gives this for Z. A W site needs one Y unless it is on column zero, and one Z unless on row zero. Every Y off row zero needs one Z, and every Z off column zero needs one Y: these are the only remaining ways to reach them from the opposite wing. This also forces |Y on row zero|=|Z on column zero|.
2. **Single-axis wings throughout:** x=(5,0), y=(0,5), z=(1,6), again with xy,xz forced. Both y,z must meet x since each needs a neighbor in the sole extra row. Their columns are distinct (they share x), as are their heavy rows. The hole is in column zero and in one of those heavy rows, which names y. The three wings now each have degree five. In particular x cannot have an interior neighbor on either y's or z's row, because of the two-step route from that wing; its three interior neighbors X occupy rows 2,3,4 with three distinct nonzero columns. Normalize to (2,1),(3,2),(4,3). The y and z banks each contain four interior neighbors, use columns 1–4 (they cannot reach x's column in two steps), and avoid their own rows. All banks are disjoint by girth. Exactly 22 permissible sites are reached from x by the degree minima, so every X has degree four and each W off column zero must have an X neighbor. Exactly 21 permissible sites are reached from z, making every Z degree four. This requires every Y and W site off row 1 to have a Z neighbor. From y, 21 sites are reached at the minimum, with room for at most one additional destination. Thus at most one of the W and Z sites off row zero can lack a Y neighbor; the combined excess in the four Y degrees above four is at most one. We test one optional omission at a time; the constraints also cover zero omissions.

## Finite search and result

Each required site/bank entry is filled by branching over all possible new edges into that bank. Choose the entry with fewest available candidates, breaking ties in the listed order. Candidates must respect the parent degree cap/sum excess, the named line restrictions on edges and two-step paths, and girth at least five in the partial graph. If an entry is already satisfied, adding other edges cannot invalidate it unless it violates one of these monotone filters. Conversely, if a hypothetical completed graph existed, it would supply an allowed edge at each unsatisfied entry. No internal W–W edges need to be chosen or ruled out.

- Corner-middle: 53 banks per side; 896 disjoint pairs meeting the balancing condition, 4,858 search nodes, none passes even these edge requirements.
- Single-axis: 11 banks per side; 44 disjoint pairs, 2,086 search nodes including all optional omissions, likewise none passes.

Exact self-contained replay, with the two cases wrapped separately:
```js
for(const profile of [0,1]){
  const report=profile===0?(()=>{
const Q=Array.from({length:25},(_,i)=>i).filter(i=>i);
const C=Q.map(i=>[i/5|0,i%5]).concat([[5,5],[6,0],[0,6]]), n=C.length;
const idx=(r,c)=>C.findIndex(([a,b])=>a===r&&b===c);
const X=[1,2,3,4].map(i=>idx(i,i));
const mask=a=>a.reduce((s,x)=>s|(1<<x),0), range=k=>Array.from({length:k},(_,i)=>i);
const diff=(a,b)=>C[a][0]!==C[b][0]&&C[a][1]!==C[b][1];
function trans(axis){
 const ans=[];
 function rec(d,V){if(d===5){ans.push(V.slice());return;}
 for(let a=0;a<5;a++){const w=axis?idx(d,a):idx(a,d);
  if(!X.includes(w)&&V.every(v=>diff(v,w)))rec(d+1,[...V,w]);}
 }
 rec(1,[]);return ans;
}
const YY=trans(0), ZZ=trans(1);
let inputs=0,rootOK=0,nodes=0,witness=null,memo={};
function solve(Y,Z){
const W=range(24).filter(i=>!X.includes(i)&&!Y.includes(i)&&!Z.includes(i));
const adj=range(n).map(()=>0), Deg=range(n).map(()=>0);
const bank=range(n).map(i=>X.includes(i)||Y.includes(i)||Z.includes(i));
const noLine=range(n).map(i=>mask(range(n).filter(j=>!diff(i,j))));
function put(i,j){adj[i]^=1<<j;adj[j]^=1<<i;const d=adj[i]>>j&1?1:-1;Deg[i]+=d;Deg[j]+=d;}
function can(i,j){if((noLine[i]>>j&1)||(adj[i]>>j&1)||(bank[i]&&Deg[i]>=4)||(bank[j]&&Deg[j]>=4))return false;
 if((adj[i]&adj[j])||(adj[i]&noLine[j])||(adj[j]&noLine[i]))return false;
 for(let q=adj[i];q;q&=q-1){let k=31-Math.clz32(q&-q);if(adj[k]&adj[j])return false;}
 return true;
}
put(24,25);put(24,26);
for(const [h,B] of [[24,X],[25,Y],[26,Z]])for(const i of B){if(!can(h,i))return false;put(h,i);}
rootOK++;
const req=[];
for(const w of W){req.push([w,X]);if(C[w][1]!==0)req.push([w,Y]);if(C[w][0]!==0)req.push([w,Z]);}
for(const y of Y)if(C[y][0]!==0)req.push([y,Z]);
for(const z of Z)if(C[z][1]!==0)req.push([z,Y]);
const bm=req.map(([i,B])=>[i,B,mask(B)]);
function rec(depth){nodes++;
 let best=null,origin;
 for(const [i,B,M] of bm)if(!(adj[i]&M)){
  const op=B.filter(j=>can(i,j));
  if(!op.length)return false;
  if(!best||op.length<best.length){best=op;origin=i;}
 }
 if(!best){witness={Y,Z,W,edges:adj.slice(),Deg:Deg.slice()};return true;}
 for(const j of best){put(origin,j);if(rec(depth+1))return true;put(origin,j);}
 return false;
}
return rec(0);
}
outer:for(const Y of YY)for(const Z of ZZ){if(Y.some(y=>Z.includes(y)))continue;if(Y.filter(y=>C[y][0]===0).length!==Z.filter(z=>C[z][1]===0).length)continue;inputs++;if(solve(Y,Z))break outer;}
return {banks:[YY.length,ZZ.length],inputs,rootOK,nodes,witness};
  })():(()=>{
const Q=Array.from({length:25},(_,i)=>i).filter(i=>i);
const C=Q.map(i=>[i/5|0,i%5]).concat([[5,0],[0,5],[1,6]]), n=C.length;
const idx=(r,c)=>C.findIndex(([a,b])=>a===r&&b===c);
const X=[1,2,3].map(i=>idx(i+1,i));
const mask=a=>a.reduce((s,x)=>s|(1<<x),0), range=k=>Array.from({length:k},(_,i)=>i);
const diff=(a,b)=>C[a][0]!==C[b][0]&&C[a][1]!==C[b][1];
function trans(axis){
 const ans=[];
 function rec(d,V){if(d===5){ans.push(V.slice());return;}
 for(let a=0;a<5;a++){const w=a===(axis?1:0)?-1:idx(a,d);
  if(w>=0&&!X.includes(w)&&V.every(v=>diff(v,w)))rec(d+1,[...V,w]);}
 }
 rec(1,[]);return ans;
}
const YY=trans(0), ZZ=trans(1);
let inputs=0,rootOK=0,nodes=0,witness=null,memo={};
function solve(Y,Z){
const W=range(24).filter(i=>!X.includes(i)&&!Y.includes(i)&&!Z.includes(i));
const adj=range(n).map(()=>0), Deg=range(n).map(()=>0);
const cap=range(n).map(i=>X.includes(i)||Z.includes(i)?4:Y.includes(i)?5:27);
const noLine=range(n).map(i=>mask(range(n).filter(j=>!diff(i,j))));
function put(i,j){adj[i]^=1<<j;adj[j]^=1<<i;const d=adj[i]>>j&1?1:-1;Deg[i]+=d;Deg[j]+=d;}
function can(i,j){if((noLine[i]>>j&1)||(adj[i]>>j&1)||Deg[i]>=cap[i]||Deg[j]>=cap[j]||Y.reduce((s,t)=>s+Math.max(0,Deg[t]-4),0)+(Y.includes(i)&&Deg[i]===4?1:0)+(Y.includes(j)&&Deg[j]===4?1:0)>1)return false;
 if((adj[i]&adj[j])||(adj[i]&noLine[j])||(adj[j]&noLine[i]))return false;
 for(let q=adj[i];q;q&=q-1){let k=31-Math.clz32(q&-q);if(adj[k]&adj[j])return false;}
 return true;
}
put(24,25);put(24,26);
for(const [h,B] of [[24,X],[25,Y],[26,Z]])for(const i of B){if(!can(h,i))return false;put(h,i);}
rootOK++;
const req=[];
for(const w of W){if(C[w][1]!==0) req.push([w,X]);if(C[w][0]!==1)req.push([w,Z]);}
for(const y of Y)if(C[y][0]!==1)req.push([y,Z]);
const opt=[...W,...Z].filter(w=>C[w][0]!==0);
let bm=[];
function rec(depth){nodes++;
 let best=null,origin;
 for(const [i,B,M] of bm)if(!(adj[i]&M)){
  const op=B.filter(j=>can(i,j));
  if(!op.length)return false;
  if(!best||op.length<best.length){best=op;origin=i;}
 }
 if(!best){witness={Y,Z,W,edges:adj.slice(),Deg:Deg.slice()};return true;}
 for(const j of best){put(origin,j);if(rec(depth+1))return true;put(origin,j);}
 return false;
}
for(const skip of opt){bm=req.concat(opt.filter(w=>w!==skip).map(w=>[w,Y])).map(([i,B])=>[i,B,mask(B)]);if(rec(0))return true;}return false;
}
outer:for(const Y of YY)for(const Z of ZZ){if(Y.some(y=>Z.includes(y)))continue;inputs++;if(solve(Y,Z))break outer;}
return {banks:[YY.length,ZZ.length],inputs,rootOK,nodes,witness};
  })();
  const expected=[[53,896,4858],[11,44,2086]][profile];
  if(report.witness || report.banks.some(n=>n!==expected[0]) ||
     report.inputs!==expected[1] || report.rootOK!==expected[1] ||
     report.nodes!==expected[2]) throw Error(JSON.stringify(report));
  console.log(report);
}
```
