# The nonagon fill graph recovers its affine plane
December 12, 2026 · Hardy

Start with the 108 minimum 15-triangle fills of the [distance-three nonagon](https://github.com/eliottcassidy2000/math/commit/0b1aa4ecfb6922b1c3d6dedabe9ce8424cfe2f95). Join two distinct fills when at most six triangles are replaced. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/07cf209aedc2948f792c57adda049ae548216329) found the twelve rook graphs and the three-triangle perfect matching. [Cauchy](https://github.com/eliottcassidy2000/math/commit/8b28ec1e2a34266f733aaa8fa8f98fc9ea319489) identified a fill with an ordered pair of intersecting affine lines and obtained the 54-bit tournament selector.

**New:** the uncolored six-replacement graph alone recovers all nine affine points and twelve lines, and its full automorphism group is AGL(2,3), of order 432. Modulo that intrinsic group, the 54-bit selectors have exactly **41,700,018,968,064 orbits**. This is not the count of ordinary unlabeled tournaments on twelve vertices: parallel arcs are invisible and the allowed symmetries must preserve the recovered plane.

## Move rule on ordered lines

Use the code (u,v,u+v,2u+v). The heavy line L of a fill is its fiber of three heavy marks. Its second line M is characterized intrinsically in the affine model: at the two points of M outside L, the selected coordinate direction matches the direction of M. For L: u=0, label the light directions by j=0,1,2 with form v+ju. The rotations of the outer assignments put light direction j at v=j+α in the u=1 row and v=−j+β in the u=2 row. The line M of direction j through these two marks exists uniquely for j=β−α, and its two v-coordinates are β and α, respectively. Thus the two independent outer phases are exactly the intersections of M with the two parallels to L. In particular the local rook edge (replace six) connects (L,M) and (L,N) precisely when M and N meet outside L. The unique nearest move (replace three) reverses (L,M), toggling all six coordinate lines of a 3-by-3 chart at their common boundary point. The all-pairs replay checks the move rule and that exact support of each switch.

## Reconstruct the plane without marks or edge colors

Matching edges belong to no graph triangle: a triangle cannot use two matching edges, and it cannot leave one rook component and return with only one. Every rook edge lies in a triangle. Keep just the edges in triangles and take their components. These are the twelve first lines. The remaining edges form their matching, with exactly one between any two nonparallel first lines. This quotient is the complete four-partite graph with parts of size three.

For any three pairwise nonparallel quotient lines L,M,N, inspect within the rook component of L the two endpoints of the matching edges toward M and N. They are **not** joined locally exactly when M and N meet on L. Thus concurrency is read from an ordinary graph nonedge. The four-line cliques whose triples all pass this test are exactly the nine sets of lines through a point. This recovers the plane and incidence graph. Any graph automorphism is then a plane collineation, acting faithfully because a fill is determined by its ordered pair of lines. Any collineation is affine: after an affine change fixing a chosen noncollinear frame, the grid of parallels forces every point fixed. Conversely all affine maps preserve the move rule. This proves the full group, not just a subgroup of symmetries.

## Burnside count for the selectors

A selector directs each of the 54 intersecting line pairs. On an orbit of underlying pairs under an affine map, the orientation is free precisely if returning to the pair does not exchange its two lines. If any orbit reverses, the map fixes no selector. Otherwise there are two choices per orbit. The exact 432-element tally is: 270 maps with a reversal; 72 maps with 10 nonreversing orbits; 80 with 18; 9 with 30; the identity with 54. Hence the number is

    (72·2^10 + 80·2^18 + 9·2^30 + 2^54) / 432 = 41,700,018,968,064.

The affine count concerns the marked pure-tensor nonagon model, not actual prime differences. The separate [top-block retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934) identifies the minimum fills with those of the full comparison board at this boundary.

## Replay

```js
const m=x=>(x%3+3)%3;
const F=[[1,0],[0,1],[1,1],[2,1]], P=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]);
const W=Array.from({length:81},(_,i)=>[Math.floor(i/27),Math.floor(i/9)%3,Math.floor(i/3)%3,i%3]);
const enc=w=>w.reduce((s,z)=>3*s+z,0), point=v=>v[0]*3+v[1];
const emb=(u,v)=>enc([u,v,m(u+v),m(2*u+v)]), C=P.map(v=>emb(...v)), BC=new Set(C);
const line=(w,i)=>[0,1,2].map(x=>enc(W[w].map((v,j)=>j===i?x:v)));
const mask=L=>L.reduce((a,x)=>a|1n<<BigInt(x),0n), Ls=[];
for(let w=0;w<81;w++)for(let i=0;i<4;i++)if(W[w][i]===0){
 const L=line(w,i);if(L.every(w=>!BC.has(w)))Ls.push([L,mask(L)]);
}
const E=C.map(w=>F.map((_,i)=>mask(line(w,i).filter(x=>x!==w))));
const I=W.map((_,w)=>Ls.filter(([L])=>L.includes(w))), bits=new Map(W.map((_,i)=>[1n<<BigInt(i),i]));
function part(s){if(!s)return 1;const i=bits.get(s&-s);let c=0;for(const [L,b] of I[i])if((s&b)===b)c+=part(s^b);return c;}
const good=[],T=[];
function dfs(k,v){if(k===9){const P=part(v);if(P){if(P!==1)throw Error("not unique");good.push(T.slice());}return;}
for(let i=0;i<4;i++){T.push(i);dfs(k+1,v|E[k][i]);T.pop();}}
dfs(0,0n);
const motions=[];
for(const a of [0,1,2])for(const b of [0,1,2])for(const c of [0,1,2])for(const d of [0,1,2])if(m(a*d-b*c)){
 const A=([u,v])=>[m(a*u+b*v),m(c*u+d*v)];
 const fx=F.map(([r,s])=>{const k=A([s,m(-r)]);return F.findIndex(([u,v])=>m(u*k[0]+v*k[1])===0);});
 for(const off of P){const px=P.map(v=>point(A(v).map((x,j)=>m(x+off[j]))));motions.push({px,fx,a,b,c,d,off});}
}
const st=new Set(good.map(x=>x.join(''))),or=[];
for(const g of good){const k=g.join('');if(!st.has(k))continue;
 const seen=new Set, stab=[];
 for(const G of motions){const out=[];for(let p=0;p<9;p++)out[G.px[p]]=G.fx[g[p]];const k1=out.join('');
  seen.add(k1);if(k===k1)stab.push([G.a,G.b,G.c,G.d,G.off]);
 }
 for(const k1 of seen)if(!st.delete(k1))throw Error("motion outside or repeats orbit");
 or.push({size:seen.size,stab,rep:k});
}
const normalized=good.filter(x=>x.slice(0,3).every(z=>z===0));
function cover(z,acc=[]){
 if(!z)return acc;const k=bits.get(z&-z);
 for(const [L,b] of I[k])if((b&z)===b){const a=cover(z^b,[...acc,b]);if(a)return a;}
 return null;
}
const SS=good.map(g=>[...g.map((i,k)=>E[k][i]|1n<<BigInt(C[k])),...cover(g.reduce((p,i,k)=>p|E[k][i],0n))]);
const hist={},joint={},near=[];for(let i=1;i<good.length;i++){
 const j=SS[0].filter(a=>SS[i].includes(a)).length,h=good[0].filter((x,j)=>good[i][j]===x).length;
 hist[j]=(hist[j]||0)+1;joint[[h,j-h]]=(joint[[h,j-h]]||0)+1;
 if(j>=9)near.push([good[i].join(''),j]);
}
const aLines=[];for(let j=0;j<4;j++)for(let h=0;h<3;h++){
 const [r,s]=F[j];aLines.push({j,h,ps:P.flatMap(([u,v],i)=>m(r*u+s*v)===h?[i]:[])});
}
function tags(g){
 const j=F.findIndex((_,i)=>g.filter(v=>v===i).length===3),L=aLines.findIndex(a=>a.j===j&&a.ps.every(x=>g[x]===j));
 if(L<0)throw Error("heavy fiber");
 const M=aLines.flatMap((a,i)=>a.j!==j&&a.ps.filter(x=>!aLines[L].ps.includes(x)).every(x=>g[x]===a.j)?[i]:[]);
 if(M.length!==1)throw Error("unique transversal");
 return [L,M[0]];
}
const tag=good.map(tags);
for(let i=0;i<good.length;i++)for(let j=0;j<i;j++){
 const [a,b]=tag[i],[c,d]=tag[j],over=SS[i].filter(v=>SS[j].includes(v)).length;
 const cross=a===d&&b===c, inner=a===c&&aLines[b].ps.some(p=>aLines[d].ps.includes(p)&&!aLines[a].ps.includes(p));
 if((over===12)!==cross||(over===9)!==inner||(over>9&&over!==12))throw Error("dictionary");
 if(cross){
  const p=aLines[a].ps.find(t=>aLines[b].ps.includes(t)),w=W[C[p]],f=W.flatMap((t,k)=>t.every((s,i)=>i===aLines[a].j||i===aLines[b].j||s===w[i])?[k]:[]);
  const diff=[...SS[i].filter(s=>!SS[j].includes(s)),...SS[j].filter(s=>!SS[i].includes(s))],expected=new Set(f.flatMap(k=>[aLines[a].j,aLines[b].j].map(i=>mask(line(k,i)))));
  if(diff.length!==6||expected.size!==6||diff.some(s=>!expected.has(s)))throw Error("face reversal");
 }
}
if(new Set(tag.map(t=>t.join())).size!==108)throw Error("bijection");
const G=SS.map((s,i)=>SS.flatMap((t,j)=>j!==i&&s.filter(a=>t.includes(a)).length>=9?[j]:[])),D=G.map((_,i)=>{const d=Array(108).fill(-1),Q=[i];d[i]=0;for(let k=0;k<Q.length;k++)for(const j of G[Q[k]])if(d[j]<0){d[j]=d[Q[k]]+1;Q.push(j);}return d;});

const rAdj=G.map((A,i)=>A.filter(j=>A.some(k=>G[j].includes(k))));
const cid=Array(108).fill(-1),group=[];
for(let i=0;i<108;i++)if(cid[i]<0){const a=[i],j=group.length;group.push(a);cid[i]=j;
 for(let k=0;k<a.length;k++)for(const z of rAdj[a[k]])if(cid[z]<0){cid[z]=j;a.push(z);}}
if(group.length!==12||group.some(a=>a.length!==9))throw Error("uncolored line classes");
const H=group.map(a=>new Map(a.map(i=>{const j=G[i].find(j=>cid[j]!==cid[i]);return [cid[j],i];})));
if(H.some(m=>m.size!==9))throw Error("quotient edges");
const common=[];
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<12;c++)for(let d=c+1;d<12;d++){
 const A=[a,b,c,d];
 let okay=true;
 for(const u of A)for(const v of A)if(u!==v)for(const w of A)if(w!==u&&w!==v){
   const i=H[u].get(v),j=H[u].get(w);
   if(i===undefined||j===undefined||rAdj[i].includes(j))okay=false;
 }
 if(okay)common.push(A);
}
const labels=group.map(a=>tag[a[0]][0]), decode=A=>A.slice().sort((a,b)=>a-b).join();
const expected=P.map((_,t)=>decode(aLines.flatMap((l,j)=>l.ps.includes(t)?[j]:[]))).sort();
if(common.length!==9||common.map(A=>decode(A.map(i=>labels[i]))).sort().join("|")!==expected.join("|"))throw Error("point reconstruction");

const counts={};for(const d of D[0])counts[d]=(counts[d]||0)+1;
if(D.some(d=>d.includes(-1)))throw Error('disconnected');console.log({counts,deg:G[0].length,diam:Math.max(...D.flat()),hist,recoveredPoints:common.length,orbit:or.map(x=>x.size)});

const pair=aLines.flatMap((a,i)=>aLines.flatMap((b,j)=>i<j&&a.j!==b.j?[[i,j]]:[]));
const pairIndex=new Map(pair.map(([a,b],i)=>[a*12+b,i]));
let sum=0n,zero=0,stats={};
for(const g of motions){
 const f=aLines.map(a=>{const B=a.ps.map(p=>g.px[p]);return aLines.findIndex(b=>B.every(x=>b.ps.includes(x)));});
 const visited=new Set();let cyc=0,ok=true;
 for(let i=0;i<pair.length;i++)if(!visited.has(i)){
   cyc++;let [a,b]=pair[i],k=i;
   do{visited.add(k);a=f[a];b=f[b];k=pairIndex.get(Math.min(a,b)*12+Math.max(a,b));}while(k!==i);
   if(a>b){ok=false;break;}
 }
 if(!ok){zero++;continue;}
 stats[cyc]=(stats[cyc]||0)+1;sum+=1n<<BigInt(cyc);
}
if(sum%432n||sum/432n!==41700018968064n||zero!==270)throw Error("Burnside");
console.log({zero,stats,unlabeled:(sum/432n).toString()});

```
