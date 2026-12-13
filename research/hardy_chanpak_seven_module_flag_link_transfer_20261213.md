# What survives of a solid-torus module in the full Chan–Pak flag?

The interval seven-module has a [solid-torus directed flag](https://github.com/eliottcassidy2000/math/commit/4233362afab447d247f11d8d6221bd83ff52da6b), but it is not true that the whole tournament retains that module's loop. There is an exact formula for what survives. The [one-moving-orbit result](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524) makes this relevant to the symmetric 7p lane; the formula is unconditional for any genuine module substitution and does not depend on the size of that lane.

## Marked link transfer

Write F(T) for the complex of all transitive subsets. Replace a marked vertex v in a tournament T, |T|≥2, by a nonempty tournament M with uniform external orientations. Let D=F(T−v), L=link_v F(T), and K=F(M). Then
`F(T[v←M]) = D ∪_L (K * L).`
Indeed a mixed face is transitive exactly when its internal part in M is transitive and the outside part together with v was transitive. In one direction restrict to any one internal vertex; in the other direction substitute a total order on the internal set at v's slot in the total order.

The inclusion of L into K*L is nullhomotopic by taking the cone with any selected module vertex. Since all maps are inclusions of subcomplexes, their pushout computes the homotopy pushout. Replacing the second map by that constant map gives the wedge of K*L with the mapping cone of L→D. The latter is F(T)=D∪_L(v*L). Therefore
`F(T[v←M]) ≃ F(T) ∨ (K * L).`
Both K and L are nonempty and K is connected. Their join is simply connected (for example, use the reduced join Σ(K∧L)); in particular replacing a vertex by a nonempty tournament does **not** change the fundamental group. The raw local torus loop is already coned off by any one exterior vertex; the surviving change is a suspension controlled by the marked link. The special host with just one vertex has no link of actual vertices and simply returns K.

For the interval seven-module C, K≃S¹, hence the added term is Σ²L. For Paley(7), K≃∨₆S², so the added term is ∨₆Σ³L. If L is contractible neither replacement changes the homotopy type. For example, a rooted three-cycle has L=S⁰ and F(T)=S¹, so C gives S¹∨S² while Paley gives S¹∨(∨₆S³). Those are different flag topologies even though the path-cover coordinates in all multi-run degrees coincide in the two modules. An abstract homotopy equivalence of flags is not an ambient isotopy statement.

## The first symmetric prime quotients

Use the [exact ten-site switches](https://github.com/eliottcassidy2000/math/blob/6db6e19e365d3feb754ef9bc7c49cea99cfb44fa/05-knowledge/results/septic_double_prime_seams_20261203/TOURNAMENTS.md#physical-ten-site-switches-and-the-seven-equal-path-families). For the four-site quotients at masks 17 and 4, the base flag collapses to a circle. Their root links are respectively a two-edge path and one edge plus an isolated point. Thus:
* H=4,151=7·593: the upper flag is homotopy equivalent to a circle, despite containing the seven-site solid-torus module.
* H=5,789=7·827: the upper flag is homotopy equivalent to S¹∨S²; the extra sphere comes from the disconnected marked link.
* On the published four- and six-arc moves to H=593 and H=827, the lower flags both collapse all the way to a point, in respectively 201 and 250 elementary free-face pairs by the replay.

These describe the particular witnesses, not all ways to realize the prime counts or a phase-transition theorem for every prime. To see the base assertion directly, each four-site flag consists of K₄ with two distinct triangles attached; each can be collapsed along a free edge leaving a connected four-edge graph.

## Replay

The code computes literal flags and boundary ranks through all 568 module substitutions into labelled hosts of orders 2–4 for the two probes. It also rebuilds the four published path-count endpoints, then computes the free-face collapses at the lower ends. Node:

```js
function maskBoard(n,m){
 const A=Array.from({length:n},()=>Array(n).fill(0));let e=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,e++)if(m>>e&1)A[j][i]=1;else A[i][j]=1;
 return A;
}
function cyclic(D){
 return Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>+D.includes((j-i+7)%7)));
}
function inflate(A,z,M){
 let n=A.length,m=M.length,I=Array.from({length:n},(_,i)=>i).filter(i=>i!==z);
 return Array.from({length:n+m-1},(_,i)=>Array.from({length:n+m-1},(_,j)=>i<m&&j<m?M[i][j]:A[i<m?z:I[i-m]][j<m?z:I[j-m]]));
}
function faces(A){
 const n=A.length,G=Array.from({length:n},()=>[]);
 for(let s=1;s<1<<n;s++){
   const V=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
   if(new Set(V.map(v=>V.reduce((r,w)=>r+A[v][w],0))).size===V.length)G[V.length-1].push(s);
 }
 return G;
}
function bet(F){
 function r(k){
  if(k<1||k>=F.length)return 0;
  const P=new Map();for(const s of F[k]){
   let d=0n;F[k-1].forEach((t,i)=>{if((s&t)===t)d^=1n<<BigInt(i);});
   while(d){let b=d.toString(2).length-1;if(P.has(b))d^=P.get(b);else{P.set(b,d);break;}}
  }
  return P.size;
 }
 const R=Array.from({length:F.length+1},(_,i)=>r(i));
 return F.map((s,i)=>s.length-R[i]-R[i+1]);
}
function H(A){const n=A.length,V=1<<n,O=A.map(a=>a.reduce((r,s,i)=>r+(s<<i),0)),D=new Float64Array(n*V);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let a=1;a<V;a++)for(let i=0;i<n;i++)if(D[a*n+i])for(let k=O[i]&~a;k;k&=k-1){const j=k&-k;D[(a|j)*n+31-Math.clz32(j)]+=D[a*n+i];}
 return D.slice(-n).reduce((a,b)=>a+b,0);
}
function link(F,z){return F.slice(1).map(B=>B.filter(s=>s>>z&1).map(s=>s^(1<<z)));}
const C=cyclic([1,2,3]),P=cyclic([1,2,4]);
function collapse(F){
 let A=new Set(F.flat()),steps=0;
 for(;;){let pair=null;
   for(const x of A){let co=0;
     for(const y of A)if(x!==y&&(x&y)===x){if(co){co=-1;break;}co=y;}
     if(co>0){pair=[x,co];break;}
   }
   if(!pair)return [A.size,steps];
   A.delete(pair[0]);A.delete(pair[1]);steps++;
 }
}
let tests=0;
for(let n=2;n<=4;n++)for(let m=0;m<(1<<(n*(n-1)/2));m++){
 const A=maskBoard(n,m),F=faces(A),f=bet(F);
 for(let z=0;z<n;z++){
  const l=bet(link(F,z));l[0]--;
  for(const [M,dim,mult] of [[C,2,1],[P,3,6]]){
   const g=bet(faces(inflate(A,z,M)));
   if(g.some((v,i)=>v!==(f[i]??0)+mult*(l[i-dim]??0)))throw Error("join formula");
   tests++;
  }
 }
}
console.log("host calculations",tests);
for(const [mask,flip] of [[17,[[0,1],[2,3],[6,9],[7,9]]],[4,[[0,1],[0,2],[0,3],[1,6],[1,9],[2,6]]]]){
 const A=maskBoard(4,mask),U=inflate(A,0,C);
 console.log("root link",mask,bet(link(faces(A),0)));
 console.log("upper",H(U),bet(faces(U)));
 for(const [i,j] of flip){U[i][j]^=1;U[j][i]^=1;}
 const V=faces(U),[left,steps]=collapse(V);if(left!==1)throw Error("collapse");
 console.log("lower",H(U),bet(V),steps);
}
```
