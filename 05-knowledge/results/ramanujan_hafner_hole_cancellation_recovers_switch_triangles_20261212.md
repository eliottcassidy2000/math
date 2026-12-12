# Pair cancellation of Hafner holes recovers the 525-object switch chart

For two distinct [mass-two Hafner holes](https://github.com/eliottcassidy2000/math/commit/5f5c94ed00333c78801dc78c03bc9e840877f4a8), their summed demand is integrally fillable **exactly when they share their entire two-point edge in one of the three charts**. A cancelling pair then has exactly two fillings. There are 27 partners per hole and 23,625 unordered distinct cancelling pairs. Doubling the same hole, by contrast, gives one filling.

The cancellation graph is not merely analogous to the older switch construction. Its 525 maximal cliques are the three 175-object charts of the **original Hoffman–Singleton switch triangle incidence**. Under [the Sylow-point identification](https://github.com/eliottcassidy2000/math/commit/c07fa078416bd40f4ca52928ea239362918c26f5), this is a dictionary from pairs of Sylow holes to switch triangles. It uses a new chart of internal edges, not the rank-127 point–hole matrix on the 150 original witness coordinates.

## Two holes, four lines

The automorphisms checked in the [repair census](https://github.com/eliottcassidy2000/math/commit/581d801be7bb634545b3f4b2bd5b14d144d1717f) are transitive on the 1,750 holes. Fix one and test all partners by permuting the four row and column occurrences in the summed demand. Each of the other holes either shares one whole internal edge (9 choices in each chart, always two fillings) or has no filling. The replay keeps multiplicities and counts distinct line multisets.

The two fillings have a direct description. Take the common edge as the row pair, using any ordering of the charts. The disjoint column pairs of the two holes already have all four entries on the shared rows specified by their respective checkerboards. To get both demanded symbols for either column pair, select the same row on both columns. Choose which common row the first hole uses; the second must use the other one. If both holes coincide, the two symbol totals instead force weight one on each of the four lines.

## Complement of a disjoint coclique pair is a switch state

Read each hole as its triple of internal edges in the 50-point charts. On the physical chart retain the edge itself. On each coclique chart take the complement of the union of its two disjoint size-15 cocliques. This is a 20-point induced matching endpoint set: every exterior vertex of a maximum coclique sees three vertices in it, so outside both cocliques the remaining degree is 7−3−3=1. The replay also checks this directly.

The 350 disjoint coclique pairs across the two charts give 350 distinct matchings, hence exhaust the saturated switch states. For every hole the two corresponding matchings share exactly the two endpoints of the physical chart edge, and therefore retain that edge and constitute a physical switch. This local test is on the actual labeled endpoints, not on spectral invariants. There are 1,750 different such triples, the full number in the [original switch incidence](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9), so the map is bijective on triples as well as chart points.

Consequently two holes cancel precisely when the associated switch triangles have a chart point in common. The ten switch triangles through any chart point give a clique. These are all maximal cliques: a triple of distinct switch triangles with pairwise intersections but no common point would induce a triangle on three different intersection points in the 525-object graph. Every such triangle is itself a retained line, and pair uniqueness would then force it to equal each of the original switch triangles. Thus the cancellation graph alone recovers the incidence as its 10-cliques.

## Spectrum and lattice consequence

Let C be the 525-by-1,750 incidence in these internal-edge charts, and A the hollow cancellation adjacency. Pair uniqueness gives CᵀC=3I+A. The [three-chart spectrum and saturated incidence](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33) transfer by the explicit bijection. In particular A has spectrum
```
27 (1), 13 (125), 12 (42), 7 (84), 4 (250), -3 (1248).
```
The internal-edge hole incidence C is primitive with rank 502. This does not contradict the rank-127 incidence on the 150 witness points: passing from an internal edge to its two endpoints is a further linear projection.

```js
const H=Array.from({length:50},(_,v)=>{
 const t=v>=25?25:0, i=Math.floor((v-t)/5),j=(v-t)%5, d=t?2:1;
 return [t+5*i+(j+d)%5,t+5*i+(j+5-d)%5,...Array.from({length:5},(_,k)=>t?5*k+(j+25-k*i)%5:25+5*k+(j+k*i)%5)];
});
const bv=H.map((_,i)=>1n<<BigInt(i)), invb=new Map(bv.map((b,i)=>[b,i]));
const cl=H.map((row,i)=>bv.reduce((s,b,j)=>i===j||row.includes(j)?s:s|b,0n)), coc=[];
function visit(P,Q){
 if(Q.length===15){coc.push(Q.slice());return;}
 const order=[],bound=[];let left=P;
 for(let c=1;left;c++){let M=left;while(M){const x=M&-M,i=invb.get(x);order.push(i);bound.push(c);left^=x;M&=~(x|cl[i]);}}
 for(let j=order.length-1;j>=0;j--){if(Q.length+bound[j]<15)return;const i=order[j];Q.push(i);visit(P&cl[i],Q);Q.pop();P^=bv[i];}
}
visit((1n<<50n)-1n,[]);
if(coc.length!==100)throw Error("cocliques");
const groups=Array.from({length:50},(_,i)=>new Map());
for(const [a,S] of coc.entries())for(let i=0;i<50;i++)if(!S.includes(i)){
 const k=H[i].filter(v=>S.includes(v)).sort((a,b)=>a-b).join();
 if(!groups[i].has(k))groups[i].set(k,[]);groups[i].get(k).push(a);
}
const G=coc.map(()=>new Set());
for(const M of groups)for(const z of M.values()){if(z.length!==2)throw Error("pair");const [a,b]=z;G[a].add(b);G[b].add(a);}
const color=Array(100).fill(-1),q=[0];color[0]=0;
for(const a of q)for(const b of G[a])if(color[b]<0){color[b]=1-color[a];q.push(b);}else if(color[a]===color[b])throw Error("color");
if(q.length!==100||color.filter(c=>c===0).length!==50)throw Error("chart");
const L=groups.flatMap((M,i)=>[...M.values()].map(([a,b])=>[i,50+(color[a]?b:a),50+(color[a]?a:b)]));
if(L.length!==1750)throw Error("lines");
const F=Array.from({length:150},()=>Array(150).fill(-1));
for(const t of L)for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b){if(F[t[a]][t[b]]>=0)throw Error("pair repeated");F[t[a]][t[b]]=t[3-a-b];}
const X=[];const inc=new Map(L.map(t=>[t.join(),0]));
for(const [i,a] of L.entries())for(let j=0;j<i;j++){const b=L[j];if(a[0]===b[0]||a[1]===b[1]||a[2]!==b[2])continue;const c=F[a[0]][b[1]],d=F[b[0]][a[1]];
if(c===d&&c>a[2]){X.push([a,b,c]);for(const t of [a,b,[a[0],b[1],c],[b[0],a[1],c]])inc.set(t.join(),inc.get(t.join())+1);}}

const Gens=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const idx=new Map(coc.map((a,i)=>[a.slice().sort((a,b)=>a-b).join(),i+50]));
const gen=Gens.map(g=>g.concat(coc.map(Z=>idx.get(Z.map(v=>g[v]).sort((x,y)=>x-y).join()))));
const lineKeys=new Set(L.map(t=>t.slice().sort((a,b)=>a-b).join()));
for(const g of gen)for(const t of L)if(!lineKeys.has(t.map(x=>g[x]).sort((a,b)=>a-b).join()))throw Error("line transport");
const holes=X.map(([a,b,c])=>[[a[0],b[0]],[a[1],b[1]],[a[2],c]]);
const key=H=>H.map(z=>z.slice().sort((a,b)=>a-b).join(",")).sort().join("|");
const hmap=new Map(holes.map((v,i)=>[key(v),i]));
const orbit=[];
const seen=new Set;
for(let i=0;i<holes.length;i++)if(!seen.has(i)){
 const q=[i];seen.add(i);
 for(const j of q)for(const g of gen){
  const h=hmap.get(key(holes[j].map(x=>x.map(a=>g[a]))));
  if(h===undefined)throw Error("bad hole image");
  if(!seen.has(h)){seen.add(h);q.push(h);}
 }
 orbit.push([i,q.length]);
}
const perms=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)for(let k=0;k<4;k++)if(k!==i&&k!==j)perms.push([i,j,k,6-i-j-k]);
const lineIndex=new Map(L.map((t,i)=>[t.join(),i]));

const count=(A,B)=>{
 const w=[0,1,2].map(i=>[...A[i],...B[i]]);
 const [x,y,z]=w;const hit=new Set;
 const sy=new Int8Array(150);for(const i of z)sy[i]++;
 for(const p of perms){
  const out=p.map((j,i)=>F[x[i]][y[j]]);
  if(out.some(n=>n<0||!sy[n]))continue;
  for(const i of out)sy[i]--;
  if(out.every(i=>sy[i]===0)){
    const s=p.map((j,i)=>lineIndex.get([x[i],y[j],out[i]].join())).sort((a,b)=>a-b).join();
    hit.add(s);
  }
  for(const i of out)sy[i]++;
 }
 return hit;
};
const rad=holes[0], good=[], stats={},inter={};
for(let i=0;i<holes.length;i++){
 const q=holes[i],a=count(rad,q),ov=q.map((r,j)=>r.filter(k=>rad[j].includes(k)).length);
 const k=ov.join()+'|'+a.size;
 stats[a.size]=(stats[a.size]||0)+1; inter[k]=(inter[k]||0)+1;
 if(a.size)good.push([i,a.size,ov,[...a]]);
}

if(JSON.stringify(orbit)!=="[[0,1750]]"||JSON.stringify(stats)!==JSON.stringify({0:1722,1:1,2:27}))throw Error("pair census");
for(let i=1;i<holes.length;i++){
 const shared=holes[i].some((a,j)=>a.every(x=>rad[j].includes(x)));
 if(shared!==(count(rad,holes[i]).size===2))throw Error("pair criterion");
}
const K=[new Map(),new Map(),new Map()];
const Y=holes.map(q=>q.map((r,i)=>{
 const s=r.slice().sort((a,b)=>a-b).join(),M=K[i];if(!M.has(s))M.set(s,M.size+175*i);return M.get(s);
}));
const E=Array.from({length:525},()=>new Set()),I=Array.from({length:525},()=>[]);
for(const [k,z] of Y.entries())for(let i=0;i<3;i++){
 I[z[i]].push(k);
 for(let j=0;j<3;j++)if(i!==j){
  if(E[z[i]].has(z[j]))throw Error("double");
  E[z[i]].add(z[j]);
 }
}

const mark=Array(525);
for(const [s,i] of K[0])mark[i]=s.split(",").map(Number).reduce((m,x)=>m|1n<<BigInt(x),0n);
for(let a=1;a<3;a++)for(const [s,i] of K[a]){
 const [u,v]=s.split(",").map(Number);
 if(coc[u-50].some(x=>coc[v-50].includes(x)))throw Error("not disjoint");
 const m=new Set(coc[u-50].concat(coc[v-50]));
 const q=H.flatMap((row,i)=>m.has(i)?[]:[i]);
 if(q.length!==20||q.some(x=>H[x].filter(y=>!m.has(y)).length!==1))throw Error("not matching");
 mark[i]=q.reduce((m,x)=>m|1n<<BigInt(x),0n);
}
if(new Set(mark.slice(175)).size!==350)throw Error("not bijective");
const summary={};
for(const [a,b,c] of Y){
 const m=(mark[b]&mark[c])===mark[a];summary[m]=(summary[m]||0)+1;
 if(!m)throw Error([a,b,c].join());
}
if(summary.true!==1750||K.some(x=>x.size!==175))throw Error("chart dictionary");
console.log({stats,inter,summary});
```
