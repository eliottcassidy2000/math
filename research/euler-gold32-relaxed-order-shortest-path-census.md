# The relaxed Gold32 graphs preserve every distance between optimal orders

The [relaxed permutohedron replay](https://github.com/eliottcassidy2000/math/blob/4d21a459b9920f9ec01d8f6facce095058f06aa4/research/elliptic-gold32-relaxed-reunion-permutohedron-collapses.md) shows a worst detour of two swaps in each graph. Those detours never affect a pair of *optimal* orders. Distances between all optimal orders, including pairs in distinct optimal components, agree with their ambient Kendall distances once one extra plane-step is permitted.

The full census of unordered distinct pairs in the relaxed graphs is:

    seed    distance preserved    two extra swaps    diameter
    55            26770                 960             13
    56             6639                 264             12
    57             2859                 144             12

Thus the first relaxation supplies a shortest route between every pair of exact optima even though the whole relaxed graph is not isometric. This is a shortest-route existence statement, not a claim that every ambient geodesic stays inside the cap.

The exact replay builds adjacency and computes graph distances by breadth-first search at every vertex. Ambient distance is the inversion count of one order in the positions of the other. The calculation is for the common named endpoint at budget 63.

```js
const out=(()=>{
const actual=(()=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);


const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const e=climb(d.masks[0],18);if(e.masks.length!==1)throw Error("57");

const P=[c.masks[0],d.masks[0],e.masks[0]],ref=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]],w=climb(P[2],24).masks[0];

const out=[];
for(let j=0;j<3;j++){
 const start=P[j],ls=B.filter((_,i)=>(w&~start)>>BigInt(i)&1n),bits=[];for(let x=w&~start;x;x&=x-1n)bits.push(x&-x);
 const Q=[start];for(let b of bits)Q.push(...Q.map(z=>z|b));
 const D=Q.map((z,i)=>ref[j][pc(i)]-18-F(z).length),V=[],ind=new Map();
 function go(a,m,s,h){
  if(a.length===ls.length){if(s<=4-j){ind.set(a.join(),V.length);V.push({a,s,h});}return;}
  for(let i=0;i<ls.length;i++)if(!(m>>i&1))go([...a,ls[i]],m|1<<i,s+D[m|1<<i],Math.max(h,D[m|1<<i]));
 }
 go([],0,0,0);
 let comps=[],adj=V.map(({a})=>a.slice(1).map((_,i)=>{let b=a.slice();[b[i],b[i+1]]=[b[i+1],b[i]];return ind.get(b.join());}).filter(x=>x!==undefined));
 const seen=new Set();
 for(let i=0;i<V.length;i++)if(!seen.has(i)){const Q=[i];seen.add(i);for(let x of Q)for(let y of adj[x])if(!seen.has(y)){seen.add(y);Q.push(y);}comps.push([Q.length,Q.filter(i=>V[i].s===3-j).length,Q.reduce((n,i)=>n+adj[i].length,0)/2]);}
 let bridges=0;for(let i=0;i<V.length;i++)if(V[i].s===4-j){const q=adj[i].filter(y=>V[y].s===3-j).map(y=>V[y].a.indexOf(543)<V[y].a.indexOf(1564));if(q.includes(true)&&q.includes(false))bridges++;}
 const g=Array.from({length:V.length},(_,i)=>{const d=new Int16Array(V.length).fill(-1),q=[i];d[i]=0;for(const x of q)for(const y of adj[x])if(d[y]<0){d[y]=d[x]+1;q.push(y);}return d;});
let h={},max=0,opens=[];
for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++){
 const A=V[a].a,B=V[b].a,pos=new Map(B.map((x,i)=>[x,i]));let k=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)k+=+(pos.get(A[i])>pos.get(A[j]));
 const e=g[a][b]-k;h[e]=(h[e]??0)+1;
 if(e&&V[a].s===3-j&&V[b].s===3-j)opens.push([a,b]);
 max=Math.max(max,g[a][b]);
}
out.push({h,max,optimalDetours:opens.length});
}
return out;})();return actual;
})();
if(JSON.stringify(out)!=="[{\"h\":{\"0\":26770,\"2\":960},\"max\":13,\"optimalDetours\":0},{\"h\":{\"0\":6639,\"2\":264},\"max\":12,\"optimalDetours\":0},{\"h\":{\"0\":2859,\"2\":144},\"max\":12,\"optimalDetours\":0}]")throw Error("distance census");
console.log(out);
```
