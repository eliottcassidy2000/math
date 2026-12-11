# All odd widths force a winding square at four ticks

Completes the parity test in [the finite strip criterion](https://github.com/eliottcassidy2000/math/commit/0df9cb34e23cdb397e574f95946e06b07b699578). This is a finite, width-independent computer proof. In the direct Rule 30 wire graph on width w≥5 and temporal period four, a rotation all of whose faces are contractible squares exists **if and only if w is even**.

In particular for every odd w≥5 the deck-invariant minimum genus in every index-D translation cover of the four-tick base equals
`
1 + wD + D − D/r
`
where r is the order of the time wrap (0,4) in the deck group. The four-tick minimum rotation is supplied by [Hardy's one-column repair](https://github.com/eliottcassidy2000/math/commit/d1872fb4d8f6e747120b0e04d4c9edbfbbd3f170); it has exactly two opposite time-winding squares. Any four-tick minimum rotation now must have at least two, and in the cover each costs D−D/r faces. A base rotation one genus higher costs at least D more handles upstairs. Together with [Littlewood's unrestricted eight-tick quadrangulation](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0), this gives an exact one-handle symmetry gap on every odd w×8: unrestricted genus 1+2w, half-shift-invariant genus 2+2w. This does not claim a twelve-tick patch result.

## Certificate

Use the earlier closed-walk criterion. There are 48 face types per anchor, including eight of span two. Enumerate all face banks with disjoint outgoing darts and no proper successor cycle inside any vertex. The first pruning mask removes shared darts and two-cycles between a pair of faces; the recursion tests all other short cycles. These are necessary conditions for a six-cycle, so no solution is lost.

There are **23,435** feasible banks and **81** different retained span-two subsets. A putative state is (older span-two subset, previous bank). For each state disjointly merge its records at the current column and look up next banks whose relative-column-zero dart mask is exactly the complement. Then check that its four local rotation tables are six-cycles. This indexes rather than approximates the allowable edges. The resulting graph has only **528** incident states and **1,056** directed edges. Its cyclic SCCs consist of twenty (2 vertices, 2 edges), two (6,8), and one (124,336). The following replay colors each of those components with two colors, checking every internal arc; the two-state components supply all even lengths. Thus the transfer has no odd directed closed walk at any length. The remaining isolated states or edges between components cannot occur on a closed walk.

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
return {dictionary:F.length,old:old.length,letters:N,nodes:nodes.size,edges:edgeCount,stats};
}
console.log(certify());
// {dictionary:48, old:81, letters:23435, nodes:528, edges:1056,
//  stats:{"2:2":20,"6:8":2,"124:336":1}}
```
