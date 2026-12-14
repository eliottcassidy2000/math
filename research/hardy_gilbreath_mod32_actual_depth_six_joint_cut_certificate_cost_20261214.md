# Exact joint certificates on the depth-six mod-32 prime witnesses

The [joint pair/cubic cut](https://github.com/eliottcassidy2000/math/blob/44f8e8cde2e108e2ec5491eb46aff9585416a41d/research/gilbreath_mod32_joint_pair_cubic_certificate_one_cut_20261214.md) was derived independently here and by Littlewood [with a mod-64 boundary example](https://github.com/eliottcassidy2000/math/blob/9bad40d9e1fec37f941c5e7c84e1e7fb02898888/research/gilbreath_mod32_joint_pair_cubic_mincut_and_mod64_triangle_20261214.md). This note supplies an exact implementation, verifies the joint weighted objective against exhaustive hitting sets, and prices the [actual depth-six prime packets](https://github.com/eliottcassidy2000/math/blob/a34a1668c24d28922c7c6b9c5e57c1434d29577c/research/gilbreath_mod32_third_order_carry_and_all_order_pascal_gadgets_20261214.md) at their own reference signs.

On the packet starting at 643301, the marked source-4 read needs **12** individual signs: 11 forced singleton reads and one read to hit two remaining pairs. On the packet starting at 1174949 it needs **11**, all forced. Neither packet has any residual cubic after the singleton reads. That is compatible with the reported flat-reference aggregate cubic mismatch: a cubic term can change the residue while still being already covered in a certificate for a different, namely the actual, reference board. Thus detecting a cubic by comparing two summaries does not imply that either real board needs a cubic constraint in its optimum certificate.

For clarity, the code refines the sender/receiver partition into five mutually exclusive classes after deleting mandatory singles. Write P and S for the signed prefix and suffix, so PS=0 mod 8 at survivors. Then type S has odd P, type R odd suffix; type U has P=2 mod 4 and type V has suffix=2 mod 4; type M has both divisible by 4. If a pair survives, its only possible types are S→R, S→V, U→R. A cubic not already hit by one of its own pairs must be S→M→R, using odd bridges. Thus start the auxiliary graph at S or U and end at R or V, with the displayed direct pair arcs and cubic bridges S→M→R. Pin unaffected gates by removing them from the toggled set *after* computing signed path sums on the supplied reference board; do not remove their original signs from the path sums. Split each retained vertex with its prescribed read capacity. Every source-to-sink path is exactly a required pair or cubic, possibly a redundant cubic already covered by a selected pair. Thus the same cut prices both kinds at once. This is a known-board certificate, not a universal adaptive query count.

The replay checks 200 signed boards against all subset hitting sets, the depth-13 pure frozen cube, and both actual prime witnesses. Weighted costs in the random checks are deliberately nonuniform.
```js
const mod=(x,m)=>(x%m+m)%m;
function paths(sign,a,j,b){
 let x=Array(a+1).fill(0);x[j]=1;
 for(let t=a;t<b;t++){const y=Array(t+2).fill(0);for(let i=0;i<=t;i++){const z=x[i]*sign[t][i];y[i]+=z;y[i+1]+=z;}x=y;}
 return x;
}
function chart(sign,w,active){
 const N=sign.length,all=sign.flatMap((r,a)=>r.map((_,j)=>[a,j])),V=active??all;
 const G=V.map(([a,j],i)=>({a,j,i,c:1+i%7,P:paths(sign,0,0,a)[j],S:paths(sign,a,j,N).reduce((s,v,h)=>s+v*w[h],0)}));
 const K=G.map(g=>G.map(h=>g.a<h.a?paths(sign,g.a,g.j,h.a)[h.j]:0));
 return {G,K};
}
function price({G,K}){
 const n=G.length,s=2*n,t=s+1,cap=Array.from({length:t+1},()=>Array(t+1).fill(0)),inf=G.reduce((s,v)=>s+v.c,1);
 const add=(i,j,w)=>cap[i][j]+=w;
 let forced=0,keep=[];
 const type=g=>g.P%2?"S":g.S%2?"R":mod(g.P,4)?"U":mod(g.S,4)?"V":"M";
 for(const g of G){
  if(mod(g.P*g.S,8)){forced+=g.c;continue;}
  const c=type(g);keep.push(g);add(2*g.i,2*g.i+1,g.c);
  if(c==="S"||c==="U")add(s,2*g.i,inf);
  if(c==="R"||c==="V")add(2*g.i+1,t,inf);
 }
 let pairs=[],triples=[];
 for(const g of keep)for(const h of keep)if(g.a<h.a){
  const i=g.i,j=h.i,B=K[i][j],a=type(g),b=type(h);
  if(mod(g.P*B*h.S,4)){pairs.push([i,j]);add(2*i+1,2*j,inf);if(!["SR","SV","UR"].includes(a+b))throw Error("pair type");}
  if(B%2&&["SM","MR"].includes(a+b))add(2*i+1,2*j,inf);
  for(const k of keep)if(h.a<k.a&&mod(g.P*B*K[j][k.i]*k.S,2))triples.push([i,j,k.i]);
 }
 let flow=0;
 while(true){
  const prev=Array(t+1).fill(-1),q=[s];prev[s]=s;
  for(let z=0;z<q.length&&prev[t]<0;z++)for(let j=0;j<=t;j++)if(cap[q[z]][j]&&prev[j]<0){prev[j]=q[z];q.push(j);}
  if(prev[t]<0)break;
  let f=Infinity;for(let v=t;v!==s;v=prev[v])f=Math.min(f,cap[prev[v]][v]);
  for(let v=t;v!==s;v=prev[v]){cap[prev[v]][v]-=f;cap[v][prev[v]]+=f;}flow+=f;
 }
 if(keep.length<=18){
  const pos=new Map(keep.map((g,i)=>[g.i,i])),supports=[...pairs,...triples].map(T=>T.reduce((s,i)=>s|1<<pos.get(i),0));let best=inf;
  for(let m=0;m<1<<keep.length;m++){
   let c=0;for(let i=0;i<keep.length;i++)if(m>>i&1)c+=keep[i].c;
   if(c<best&&supports.every(T=>T&m))best=c;
  }
  if(flow!==best)throw Error("vertex cut vs full hitting set");
 }
 return {price:forced+flow,forced,pairs:pairs.length,triples:triples.length};
}
let seed=301;
const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let j=0;j<200;j++){
 const N=3+j%5;
 const sign=Array.from({length:N},(_,a)=>Array.from({length:a+1},()=>rnd()>>>31?1:-1));
 const w=Array.from({length:N+1},()=>Number(rnd()>>>27)-15);
 price(chart(sign,w,sign.flatMap((r,a)=>r.flatMap((_,j)=>(rnd()>>>30)!==0?[[a,j]]:[]))));
}
function actual(p,i){
 const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 const q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))q.push(n);if(q.join()!==p.join())throw Error("prime");
 const a=p.slice(1).map((v,i)=>(v-p[i])/2),N=a.length-1,w=a.map((v,j)=>j===i?v*(-1)**(N-i):0);
 const rows=[];let g=a;while(g.length>1){const h=g.slice(1).map((v,i)=>v-g[i]);if(h.includes(0))throw Error("tie");rows.unshift(h.map(Math.sign));g=h.map(Math.abs);}
 const c=chart(rows,w);c.G.forEach(v=>v.c=1);return price(c);
}
const p=[643301,643303,643369,643373,643403,643421,643429,643439],q=[1174949,1174951,1174969,1174973,1175003,1175021,1175029,1175039];
const vals=[actual(p,4),actual(q,4)];
const board=chart(Array.from({length:13},(_,a)=>Array(a+1).fill(1)),Array.from({length:14},(_,i)=>i===5?1:0),[[3,2],[9,2],[12,5]]);
const cube=price(board);if(cube.forced||cube.pairs||cube.triples!==1||cube.price!==1)throw Error("pure cube");
if(JSON.stringify(vals)!==JSON.stringify([{price:12,forced:11,pairs:2,triples:0},{price:11,forced:11,pairs:0,triples:0}]))throw Error("prime cert");
console.log({vals,cube});
```
