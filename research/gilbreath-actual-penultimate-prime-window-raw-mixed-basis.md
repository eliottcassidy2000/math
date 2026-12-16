# Raw mixed-coordinate cost on the verified penultimate reference

The [actual consecutive prime window](https://github.com/eliottcassidy2000/math/blob/76a8a2d6b11b073fe02a4d24ee3fe54038fb48fe/research/gilbreath-single-boundary-sign-actual-billion-prime-windows.md) starting at 514960261 has gaps (28,18,14,12,10,8,6,4). Its weak decreasing orientation has one exception, ((6,0)), when ties are assigned the usual sign. Switching the sign convention globally only multiplies every complete path by the same sign, because path length is fixed. Thus the frozen binary mixed masks are exactly those of the positive reference with just ((6,0)) negated.

For each pair of individually mod-four-invisible gates use only its four raw configurations: reference, each singleton, and both together. The mixed response is the alternating sum divided by eight, reduced modulo two. **The minimum number of distinct raw configurations giving a full mixed basis is 13**, with exactly four minimum unordered bases in this menu. This is a cost for forming a basis with shared raw configurations, not a fault-correction guarantee and not a claim that moving primes realizes the edits.

Use [Kaczynski's two later witnesses](https://github.com/eliottcassidy2000/math/blob/df22fb406d80215bc29c9d0b0544a45bd39a33d5/research/gilbreath-fourth-bit-sharp-reusable-later-witnesses.md) ((3,1),(3,3)). The earlier gates and binary supports can be chosen as
```
(1,1) (3,1) : {1,2}
(1,3) (3,1) : {3,4}
(2,2) (3,1) : {2,4}
(1,5) (3,3) : {5,6}
(2,3) (3,3) : {3,5}
```
These five pairs give a tree on sources 1 through 6. There are seven distinct singles, five double configurations, and one shared reference. For optimality, exact integer path propagation gives nine eligible gates and eight nonzero mixed pairs. Exhaust their independent subsets; any spanning menu contains a basis and removing pairs never increases the number of raw configurations. Every minimum basis has five pairs and seven singles, including the possibility of using one gate as both an earlier and a later gate. This prices the physical experimental menu, not just the graph cut distance from the [paired error model](https://github.com/eliottcassidy2000/math/blob/76e574453d3f3f18f050aa5757d4fffa9ef89495/research/ramanujan-gilbreath-mixed-reference-pair-error-distance.md). Compare [Riemann's once-only shared-raw fault model](https://github.com/eliottcassidy2000/math/blob/97c12a3e572bbb2ec5752c0a4986a900cae3cfdd/research/gilbreath-mixed-raw-once-only-one-error-linear-bank.md), which imposes an extra task.

```js

function check(){
 const P=8,ref="6,0";
 function fun(tog){
  let v=Array.from({length:P},(_,i)=>Array.from({length:P},(_,j)=>+(i===j)));
  for(let u=1;u<P;u++)v=v.slice(1).map((z,i)=>{
   const g=[u,i].join(),f=(g===ref?-1:1)*(tog.includes(g)?-1:1);
   return z.map((x,k)=>f*(x+v[i][k]));
  });
  return v[0];
 }
 const v=fun([]),G=[],F=new Map();
 for(let u=1;u<P;u++)for(let i=0;i<P-u;i++){
  const x=[u,i].join(),s=fun([x]);if(s.every((n,j)=>(n-v[j])%4===0)){G.push([u,i]);F.set(x,s)}
 }

 const A=[];
 for(let i=0;i<G.length;i++)for(let j=0;j<G.length;j++){
  const g=G[i],h=G[j];if(g[0]>=h[0])continue;
  const x=g.join(),y=h.join();
  const f=fun([x,y]).map((z,a)=>z-F.get(x)[a]-F.get(y)[a]+v[a]);
  let S=f.flatMap((z,k)=>(z/8)&1?[k]:[]);
  if(S.length)A.push({i,j,g,h,S,r:S.reduce((m,x)=>m|1<<x,0)});
 }
 let out={best:Infinity,ways:0,w:null,pairs:A.length,gates:G.length};
 function cs(start,cur,B,used){
  const k=cur.length,c=B.flatMap((v,i)=>v?[i]:[]).length;
  const old=used.size;
  if(c===5){let price=1+k+old;if(price<out.best){out.best=price;out.w=cur;out.ways=0;}if(price===out.best)out.ways++;return;}
  if(A.length-start<5-c||1+5+old>out.best)return;
  for(let n=start;n<A.length;n++){const o=A[n];let a=o.r,b=B.slice();
   for(let j=P-1;j>=0;j--)if(a>>j&1){if(b[j])a^=b[j];else{b[j]=a;cs(n+1,[...cur,[o.g,o.h,o.S]],b,new Set([...used,o.i,o.j]));break}}
  }
 }
 cs(0,[],Array(P).fill(0),new Set());
 return out;
}
const r=check(); if(r.best!==13||r.ways!==4||r.pairs!==8||r.gates!==9)throw Error(JSON.stringify(r)); console.log(r);
```
