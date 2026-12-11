# Exact counts for all spatial shears of the four-tick Rule 30 wire board

Combine the [all-width face transfer](https://github.com/eliottcassidy2000/math/commit/d8a26a872e95c85a86edea73f4fc0c71a88ca3e8) with [Gauss's independent untwisted census](https://github.com/eliottcassidy2000/math/commit/679dda4cb8a062b532b4cdb0b5d5952cc1d85437). Take the quotient of the step lattice by (0,4) and (w,s), w≥5, s modulo 4. Count labeled rotations in which every face is a square closing in the original lattice. This is the full rotation problem, not a one-column restriction.

For odd w the counts at s=0,1,2,3 are exactly (0,0,16,0). Thus shifting the spatial wrap by two time steps removes the winding obstruction at **every** odd width, and there are exactly 16 labeled repairs of this kind at each width. The resulting rotation lifts to minimum genus without a voltage penalty in every further translation cover. For odd shear the zero count only says some winding is necessary in any all-square rotation, not that all-square rotations cannot exist.

For w=2n≥6 put L_n=α^n+β^n with α,β=(11±sqrt(65))/2. The exact counts are
`
s=0: 44+8(−1)^n+6·2^n+2·5^n+2L_n,
s=1,3: 2·2^n−2·5^n+2L_n,
s=2: 4−8(−1)^n+6·2^n+2·5^n+2L_n.
`
For example w=6 gives (2072,1504,2048,1504).

## Twisted closure and proof

The four-tick face bank is equivariant under τ:t↦t+1. On a spatial shear, after w anchor steps the state must be τ^s of its original state (the opposite sign convention just exchanges s=1 and 3). The same column test gives a bijection to labeled rotations included here. In particular a path to τ^s of its start must lie in one strongly connected component: apply the time-shift automorphism to the entire path and concatenate its translates until returning. Count such paths by the corresponding twisted trace of A^w for the transfer adjacency matrix A restricted to the union of cyclic components, with only internal edges. Neither rotations nor translations are quotiented out; column zero is a fixed part of the labeled board.

For reproducibility, the code below explicitly rotates the full letter's turn data and the old span-two bank's face mask and verifies this permutation preserves all transfer arcs. It then verifies an annihilator on the entire recurrent transfer:
`
(A²)^2 P(A²)=0,
P(X)=(X−1)(X+1)(X−2)(X−5)(X²−11X+14).
`
Thus all twisted traces, at either width parity as n increases, satisfy the degree-six recurrence P once n≥2. The displayed formulas do also; matching six consecutive initials for each parity and shear proves the counts for every stated width. The replay checks widths 5 through 16 and checks exact matrix annihilation, not just guessed scalar recurrences.

```js
function certify(){
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],dict=new Map();
for(let z=0;z<1296;z++){
 let s=[z%6,Math.floor(z/6)%6,Math.floor(z/36)%6,Math.floor(z/216)];
 if(s.some((a,i)=>(a+3)%6===s[(i+1)%4]))continue;
 let x=0,t=0,R=[];
 for(const a of s){R.push([x,t,a]);x+=dx[a];t+=dt[a];}
 if(x||t||new Set(R.map(([u,v])=>[u,v].join())).size!==4)continue;
 const m=Math.min(...R.map(a=>a[0]));
 for(let j=0;j<4;j++){
 const S=R.map(([u,v,a])=>[u-m,(v+j+4)%4,a]);
 dict.set(S.slice().sort().join(";"),S);
 }
}
const F=[...dict.values()].map(R=>({
 d:R.map(([x,t,e])=>6*(x*4+t)+e),
 T:R.map((_,i)=>{const [x,t,d]=R[(i+1)%4];return [6*(x*4+t)+(R[i][2]+3)%6,d];})}));
const M=F.map(({d,T},i)=>F.reduce((a,{d:q,T:U},j)=>
 j!==i&&!d.some(v=>q.includes(v))&&!T.some(([o,v])=>U.some(([o2,v2])=>Math.floor(o/6)===Math.floor(o2/6)&&o%6===v2&&v===o2%6))
 ?a|(1n<<BigInt(j)):a,0n));
const bits=new Map(F.map((_,i)=>[1n<<BigInt(i),i])),ss=new Int8Array(72).fill(-1);
const letters=[],span=F.map((f,i)=>f.d.some(x=>x>=48)?i:-1).filter(i=>i>=0);
const sp=new Map(span.map((i,j)=>[i,1<<j]));
function rec(z,d,m,T){
 letters.push({d:d.slice(),m,T:T.map(a=>a.slice())});
 for(let b=z;b;b&=b-1n){
 const i=bits.get(b&-b),f=F[i];for(const [o,p] of f.T)ss[o]=p;
 let ok=true;
 for(const [o,p] of f.T){
 const base=o-o%6;let v=p,k=1;
 while(v!==o%6&&ss[base+v]>=0&&k<=6){v=ss[base+v];k++;}
 if(v===o%6&&k!==6){ok=false;break;}
 }
 if(ok){
 const r=d.slice(),u=T.map(a=>a.slice());
 for(const j of f.d)r[Math.floor(j/24)]|=1<<(j%24);
 for(const [o,p] of f.T)u[Math.floor(o/24)].push(o%24,p);
 rec((b&(b-1n))&M[i],r,m|(sp.get(i)||0),u);
 }
 for(const [o] of f.T)ss[o]=-1;
 }
}
rec((1n<<BigInt(F.length))-1n,[0,0,0],0,[[],[],[]]);
const old=Array.from(new Set(letters.map(a=>a.m)));
const oldData=new Map(old.map(m=>[m,letters.find(b=>b.m===m)]));
const buckets=new Map();
letters.forEach((a,i)=>{const b=buckets.get(a.d[0])??[];b.push(i);buckets.set(a.d[0],b);});
const N=letters.length,mask=(1<<24)-1,out=new Map(),inn=new Map(),temp=new Int8Array(24);let edgeCount=0;
for(const m of old){
 const a=oldData.get(m);
 for(let j=0;j<N;j++){
 const b=letters[j];if(a.d[2]&b.d[1])continue;
 const cands=buckets.get(mask^a.d[2]^b.d[1]);if(!cands)continue;
 for(const k of cands){
 const c=letters[k];temp.fill(-1);let ok=true;
 for(const L of [a.T[2],b.T[1],c.T[0]])for(let z=0;z<L.length;z+=2){
 if(temp[L[z]]!==-1){ok=false;break;}temp[L[z]]=L[z+1];
 }
 if(!ok)continue;
 for(let i=0;i<24;i+=6){
 let v=0,u=0;
 for(let s=0;s<6;s++){if(v<0||(u>>v&1)){ok=false;break;}u|=1<<v;v=temp[i+v];}
 if(!ok||v!==0){ok=false;break;}
 }
 if(!ok)continue;
 const x=m*N+j,y=b.m*N+k;const ox=out.get(x)??[],iy=inn.get(y)??[];
 ox.push(y);iy.push(x);out.set(x,ox);inn.set(y,iy);edgeCount++;
 }
 }
}
// Isolated states cannot lie on a walk. Kosaraju on the states with edges.
const nodes=new Set([...out.keys(),...inn.keys()]),seen=new Set(),order=[];
function dfs(v){if(seen.has(v))return;seen.add(v);for(const w of out.get(v)??[])dfs(w);order.push(v);}
for(const v of nodes)dfs(v);
seen.clear();const comps=[];
function rev(v,C){if(seen.has(v))return;seen.add(v);C.push(v);for(const w of inn.get(v)??[])rev(w,C);}
for(const v of order.reverse())if(!seen.has(v)){const C=[];rev(v,C);comps.push(C);}
const stats={};
for(const C of comps){
 const set=new Set(C),color=new Map();let edges=0;
 function paint(v,s){
 if(color.has(v)){if(color.get(v)!==s)throw Error("odd component");return;}
 color.set(v,s);
 for(const w of out.get(v)??[])if(set.has(w)){edges++;paint(w,1-s);}
 }
 paint(C[0],0);
 if(edges){const k=C.length+":"+edges;stats[k]=(stats[k]??0)+1;}
}
const dkey=a=>a.slice().sort((x,y)=>x-y).join(",");
const lookup=new Map(F.map((f,i)=>[dkey(f.d),i]));
const turn=F.map(f=>lookup.get(dkey(f.d.map(d=>24*Math.floor(d/24)+(d+6)%24))));
const maskPerm=(m)=>span.reduce((z,i,j)=>m>>j&1?z|sp.get(turn[i]):z,0);
function rotL(x){let d=x.d.map(q=>((q<<6)|(q>>>18))&mask);let T=x.T.map(a=>{const b=[];for(let j=0;j<a.length;j+=2)b.push((a[j]+6)%24,a[j+1]);const t=[];for(let j=0;j<b.length;j+=2)t.push([b[j],b[j+1]]);return t.sort((a,b)=>a[0]-b[0]).flat();});return [d,T];}
const Lkey=x=>x.d.join(",")+":"+x.T.map(a=>{const b=[];for(let j=0;j<a.length;j+=2)b.push([a[j],a[j+1]]);return b.sort((a,b)=>a[0]-b[0]).flat().join(",");}).join(";");
const Lindex=new Map(letters.map((x,i)=>[Lkey(x),i]));
if(Lindex.size!==N)throw Error("letter ambiguity");
const letterPerm=letters.map(x=>{const [d,T]=rotL(x);return Lindex.get(Lkey({d,T}));});
const tau=v=>maskPerm(Math.floor(v/N))*N+letterPerm[v%N];
for(const v of nodes){if(!nodes.has(tau(v)))throw Error("shift missing");for(const w of out.get(v)??[])if(!(out.get(tau(v))??[]).includes(tau(w)))throw Error("shift arc");}
return {stats,components:comps.filter(C=>C.length>1),graph:[...nodes].map(v=>[v,tau(v),out.get(v)??[]])};
}
function audit({graph,components}){
 const owner=new Map();components.forEach((C,k)=>C.forEach(v=>owner.set(v,k)));
 const xs=graph.filter(([v])=>owner.has(v)), ix=new Map(xs.map(([v],i)=>[v,i]));
 const G=xs.map(([v,t,o])=>o.filter(w=>owner.get(v)===owner.get(w)).map(w=>ix.get(w)));
 const tau=xs.map(([v,t])=>ix.get(t)), N=G.length;
 const Id=G.map((_,i)=>new Map([[i,1n]]));
 function step(A){return G.map(row=>{const B=new Map();for(const j of row)for(const [k,v] of A[j])B.set(k,(B.get(k)??0n)+v);return B;});}
 const coeff=[-140n,208n,39n,-190n,100n,-18n,1n];
 let A=step(step(step(step(Id)))), Z=G.map(()=>new Map());
 for(const c of coeff){
 A.forEach((row,i)=>{for(const [k,v] of row)Z[i].set(k,(Z[i].get(k)??0n)+c*v);});
 A=step(step(A));
 }
 if(Z.some(row=>[...row.values()].some(v=>v!==0n)))throw Error("recurrence");
 const counts=[];let X=Id;
 let L0=2n,L1=11n;
 const Lucas=[L0,L1];for(let i=2;i<=9;i++)Lucas.push(11n*Lucas.at(-1)-14n*Lucas.at(-2));
 for(let w=0;w<=16;w++){
 const c=[0n,0n,0n,0n];
 X.forEach((row,i)=>{let j=i;for(let s=0;s<4;s++){c[s]+=row.get(j)??0n;j=tau[j];}});
 if(w>=5){
 const n=Math.floor(w/2),s=((-1n)**BigInt(n)),D=2n**BigInt(n),F=5n**BigInt(n),L=Lucas[n];
 const expect=w%2?[0n,0n,16n,0n]:
 [44n+8n*s+6n*D+2n*F+2n*L, 2n*D-2n*F+2n*L, 4n-8n*s+6n*D+2n*F+2n*L,2n*D-2n*F+2n*L];
 if(c.some((v,i)=>v!==expect[i]))throw Error("trace "+w);
 counts.push([w,...c.map(String)]);
 }
 X=step(X);
 }
 return counts;
}
console.log(audit(certify()));
```
