# Exact mod-16 sign certificates are bipartite

This refines the [joint-gate certificate and actual prime witnesses](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md). One apex and any number of named source vectors share the same rooted comparison cone; the sources and their signed flat terms are given. A sign certificate at a board x fixes physical gate signs so that the signed outputs mod 16 are independent of all other signs. Unread signs vary independently in this model.

After removing the flat term and dividing by four, write the vector-valued correction over Z/4 as
`F(x)=−Σ L_g x_g + 2Σ_{g<h} Q_gh x_g x_h`.
For g=(a,j) and h=(b,k) with a<b, put
`L_g=P_g S_g`, `Q_gh=P_g binom(b−a,k−j) S_h mod 2`, where `P_(a,j)=binom(a,j)` and `S_g` is the vector of sourced suffix values. Two same-layer gates have no edge. Let G be the undirected graph of nonzero Q vectors. At the full board x, call g essential by itself if
`D_g=−L_g+2Σ_h Q_gh x_h ≠ 0 mod 4`.
Let E be this set.

**Theorem.** The exact certificate cost at x for unit sign-read costs is
`|E| + maximum_matching_size(G−E)`.
With nonnegative read costs it is the cost of E plus the minimum cut in the usual weighted bipartite cover network on G−E.

Every certificate must include E, since toggling just one of these signs changes at least one output. The remaining reads must cover G−E, by taking the mixed difference of two unread neighbors. Conversely, if the read set contains E and covers G, all neighbors of any unread sign are read. Its residual linear coefficient therefore equals its full-board derivative D_g, which is zero, and there are no unread quadratic edges.

The nontrivial simplification is **G−E is bipartite with parts determined just by prefix parity**. Each g outside E has even L_g in every coordinate (the quadratic part of D_g is even). If P_g is odd, its suffix must therefore be zero mod 2. Any surviving edge must run from an earlier odd-prefix gate to a later gate with nonzero suffix mod 2. This later nonessential gate must have even prefix. The classification holds across all comparison layers, not just on a pair of layers. Maximum matching therefore gives the cover number by König's theorem. For weights, direct each edge from the odd side to the even side with capacity greater than the total cost. Attach the source to odd gates and even gates to the sink with capacities their read costs. Finite cuts encode covers, with either deleting an odd vertex from the source side or keeping an even vertex on it paying that vertex’s cost.

This is an offline certificate at a nominated board. It does not give an online query strategy that knows E before probing, nor a lower bound against an algorithm using dependencies specific to actual prime signs. It measures signed mod-16 reads from one shared apex, not integer wall heights.

## Actual prime fixtures

For the two depth-three entire sources at starts 5717 and 7741, the exact minimum is **4** sign reads each, compared with **5** needed by a single fixed read set that must handle every frozen sign assignment. For the two depth-seven named sources at starts 941023 and 6037639, the minima are **14** and **15** (12 essential plus a matching of size 2, and 14 essential plus a matching of size 1). A single fixed set that handles all frozen assignments on either chart needs **17**. The underlying prime packets, consecutiveness and absence of ties are checked in the [source proof](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md). These are interior cones.

## Two diagnostic colors detect every nontrivial Lucas face

Separately, take a dyadic wall distance N=2^m−1, and assume an odd half-source at every position or permit separately chosen binary diagnostic marks. At any odd-prefix gate (a,j), Lucas gives j⊆a in the bit order. The suffix support is exactly the coordinate face of positions i=j+k with k⊆N−a. It is nontrivial since a<N. Every positive-dimensional face occurs.

Two binary source channels suffice to make a suffix visible at *every* odd-prefix gate. Use F4=F2[ω], ω²+ω+1=0, and assign the point v the two coordinate bits of `f(v)=∏_i(1+ω v_i)`. A face with d free coordinates and b fixed ones has XOR `ω^d (1+ω)^b≠0`: sum one factor per free coordinate and multiply the fixed factors. If these channels are included, every odd-prefix gate has odd linear coefficient in at least one channel. All belong to E and no residual matching remains. The cost can increase because the requested output has grown; this is a diagnostic design, not cheaper access to the original scalar. A single channel is impossible for m≥2: making every edge XOR nonzero forces the checkerboard marking, whose XOR on every square vanishes. For m=1 a single channel suffices. To tolerate loss of any one of three channels, use the two coordinates and their XOR; every nonzero face read has weight 2. Two channels cannot tolerate one loss when m≥2 by the single-channel obstruction.

The [Pascal graph-rank dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) measures the mass of pulses, and the [parity-probe dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md) allows a single read to return XOR of arbitrary physical marks. Here a read is one comparison, on a nominated board. The F4 labels are a finite recursive mask, not an arithmetic claim about actual prime parity or a global descent construction.

## Replay

Compares the matching formula with direct signed propagation under every gate completion for candidate certificates on 384 deterministic small boards, replays four actual sign boards, and checks 9,330 nonzero faces.

```js
const mod4=x=>x&3;
function cert(w,m){
 const N=w[0].length-1,C=Array.from({length:N+1},()=>[]);
 for(let a=0;a<=N;a++)for(let j=0;j<=a;j++)C[a][j]=j===0||j===a?1:C[a-1][j-1]+C[a-1][j];
 const B=(a,j)=>j<0||j>a?0:C[a][j], A=[];
 for(let a=0;a<N;a++)for(let j=0;j<=a;j++){
  const P=B(a,j),S=w.map(v=>mod4(v.reduce((z,b,i)=>z+B(N-a,i-j)*b,0)));
  A.push({a,j,P,S,L:S.map(s=>mod4(-P*s)),Q:[]});
 }
 const D=A.map(g=>g.L.slice());
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const g=A[i],h=A[j];if(g.a===h.a)continue;
  const v=h.S.map(s=>2*((g.P&1)&(B(h.a-g.a,h.j-g.j)&1)&(s&1)));
  if(!v.some(Boolean))continue;
  g.Q.push(j);h.Q.push(i);
  for(let k=0;k<v.length;k++){D[i][k]=mod4(D[i][k]+v[k]*m[j]);D[j][k]=mod4(D[j][k]+v[k]*m[i]);}
 }
 const required=D.map(d=>d.some(Boolean)), right=A.map(()=>-1);
 function aug(i,seen){
  for(const j of A[i].Q)if(!required[j]&&!seen.has(j)){
   if((A[i].P&1)===(A[j].P&1))throw Error("not bipartite");
   seen.add(j);if(right[j]<0||aug(right[j],seen)){right[j]=i;return true;}
  }return false;
 }
 let match=0;for(let i=0;i<A.length;i++)if(!required[i]&&(A[i].P&1)&&aug(i,new Set()))match++;
 const req=required.filter(Boolean).length;
 return {A,required,req,match,total:req+match,union:A.filter(g=>g.Q.length||g.L.some(Boolean)).length};
}
function marks(g){
 let y=g.slice(),z=[];while(y.length>1){const d=y.slice(1).map((n,i)=>n-y[i]);z.push(d.map(n=>+(n<0)));y=d.map(Math.abs);}
 return z.reverse().flat();
}
function fixture(g,mark){
 const N=g.length-1,w=g.map((x,i)=>((N-i)%2?-x:x)*(mark===null||i===mark?1:0)),c=cert([w],marks(g));
 return [c.req,c.match,c.total,c.union];
}
const packets=[[5717,5737,5741,5743,5749],[7741,7753,7757,7759,7789],
 [941023,941027,941041,941093,941099,941117,941119,941123,941131],
 [6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739]];
for(let i=0;i<packets.length;i++){const p=packets[i];console.log(fixture(p.slice(1).map((x,j)=>(x-p[j])/2),i<2?null:3));}
function brute(c,w,m){
 const {A}=c,K=A.length,N=w[0].length-1,values=[];
 for(let x=0;x<(1<<K);x++){
  const s=[1];for(let a=0;a<N;a++){
   const n=Array(a+2).fill(0);
   for(let j=0;j<=a;j++){const e=x&(1<<(a*(a+1)/2+j))?-1:1;n[j]+=e*s[j];n[j+1]+=e*s[j];}
   s.splice(0,s.length,...n);
  }
  values.push(w.map(v=>v.reduce((z,k,i)=>z+2*k*s[i],0)&15).join(","));
 }
 const t=m.reduce((z,b,i)=>z+(b<<i),0);
 let best=K;
 for(let mask=0;mask<(1<<K);mask++){
  const z=mask.toString(2).replace(/0/g,"").length;if(z>=best)continue;
  const free=((1<<K)-1)^mask;let good=true;
  for(let sub=free;sub;sub=(sub-1)&free)if(values[t^sub]!==values[t]){good=false;break;}
  if(good)best=z;
 }
 if(best!==c.total)throw Error("bad minimum");
}
let seed=8153;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>12};
for(let i=0;i<384;i++){const N=1+i%4,K=N*(N+1)/2,v=1+i%3;
 const w=Array.from({length:v},()=>Array.from({length:N+1},()=>rand()%17-8)),m=Array.from({length:K},()=>rand()&1);
 brute(cert(w,m),w,m);
}
console.log("384 exhaustive minimum comparisons");

const mul4=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&4)a^=7;}return c;};
let faces=0;
for(let m=1;m<=8;m++){
 const P=1<<m,W=Array.from({length:P},(_,v)=>{let x=1;for(let i=0;i<m;i++)if(v&(1<<i))x=mul4(x,3);return x;});
 for(let a=0;a<P-1;a++)for(let j=a;;j=(j-1)&a){
  const f=P-1-a;let z=0;
  for(let k=f;;k=(k-1)&f){z^=W[j|k];if(!k)break;}
  if(z===0)throw Error("face disappeared");
  faces++;if(!j)break;
 }
}
console.log(faces+" nonzero diagnostic faces");
```
