# The first positive-entropy characteristic trit returns are 12 and, among odd orders, 15

Session 292, 2026-12-11. In the [characteristic-shear theorem](https://github.com/eliottcassidy2000/math/blob/b37e5efaa7ad481e2227a4af5080b148fd3ee97b/05-knowledge/results/fermat_rule30_trit_helical_characteristic_domain_walls_20261211.md), a bi-infinite trit board returning by \(T^h w=S^k w\) is spatially periodic unless \(k=h\). At \(h=k=2\), the exceptional tapes are interfaces between periodic tails, not a recurrent source of independent choices. Here the characteristic case is computed through order 15. **The first recurrent branching is at order 12. The first spatially nonperiodic odd characteristic order is 15, and it already has positive spatial entropy.**

The growth factor at order 12 is the unique real \(\lambda>1\) satisfying \(\lambda^{-10}+\lambda^{-14}=1\), approximately \(1.06006265\). At order 15 the reciprocal growth factor is rigorously between \(91935849/10^8\) and \(91935851/10^8\), giving \(\lambda\) approximately \(1.08771497\). These are spatial language growth factors for the specified helical return, not trit ancestor-collision rates or finite-seed growth rates.

## Exact graph and pruning

The vertices are the ordered trit blocks of length \(h\). Keep a de Bruijn edge exactly if the \(h\)-step light cone of its \(h+1\) input trits equals the last trit, the equation \(T^h w=S^h w\). To avoid rebuilding each triangle, let \(P_h(x)\) be the last value computed from an \((h+1)\)-trit block encoded by \(x\) with its first digit least significant. With \(P_0=(0,1,2)\) and \(N=3^h\),
\[
P_h(x)=F\bigl(P_{h-1}(x\bmod N),P_{h-1}(\lfloor x/3\rfloor)\bigr).
\]
Remove sources and sinks iteratively. Precisely the vertices on bi-infinite paths survive. Then decompose into strongly connected components. A cyclic component with its edge count equal to its vertex count is a simple directed cycle. If every recurrent component is such a cycle, its internal trace has zero entropy, but a connection between components can still yield a wall. If the pruned graph has neither a connection nor a branching component, every bi-infinite path is cyclic.

| \(h\) | Pruned vertices | Recurrent components | Branching components (vertices/edges) | Edges between components |
|---:|---:|---:|:---|---:|
| 1 | 1 | 1 | none | 0 |
| 2 | 5 | 3 | none | 4 |
| 3 | 1 | 1 | none | 0 |
| 4 | 9 | 3 | none | 8 |
| 5 | 6 | 2 | none | 0 |
| 6 | 54 | 5 | none | 29 |
| 7 | 15 | 2 | none | 0 |
| 8 | 73 | 4 | none | 72 |
| 9 | 46 | 2 | none | 0 |
| 10 | 26 | 4 | none | 20 |
| 11 | 1 | 1 | none | 0 |
| 12 | 661 | 11 | 117/124, 123/130 | 430 |
| 13 | 144 | 2 | none | 0 |
| 14 | 85 | 5 | none | 28 |
| 15 | 953 | 9 | 872/943 | 0 |

For odd \(h<15\), no connections and no branching occur. The positive-entropy parts at 12 and 15 do not come from a smaller divisor order: all proper-divisor characteristic graphs have zero entropy. Their boards survive at every multiple of the respective order.

## Order 12: exact compression, determinant, and entropy

In a branching component retain the vertices with more than one internal outgoing edge. Replace each outgoing edge and subsequent uniquely forced steps by a single edge to the next retained vertex, of length equal to the number of ordinary edges. A forced cycle without a retained vertex cannot occur within a strongly connected branching component. If \(z\) marks length, the retained matrix \(B(z)\) has an entry \(z^\ell\) for each such corridor of length \(\ell\). Eliminating the acyclic forced vertices by the Schur complement gives \(\det(I-zA)=\det(I-B(z))\), for the original component adjacency \(A\).

Each of the two order-12 components compresses to seven branch vertices. At every branch there is exactly one 10-step and one 14-step choice, independent of which branch was reached. Thus the weighted matrix has constant row sum \(z^{10}+z^{14}\), settling the Perron equation exactly. The two compact graphs are isomorphic with lengths kept. In zero-based vertex order each list below has one row per vertex; \(j:\ell\) is destination and length.

~~~text
3:14, 2:10 ; 3:14, 2:10 ; 4:14, 5:10 ; 2:14, 4:10 ; 5:14, 6:10 ; 6:14, 1:10 ; 0:14, 3:10
4:14, 5:10 ; 4:14, 5:10 ; 0:10, 3:14 ; 4:10, 1:14 ; 6:10, 5:14 ; 2:10, 6:14 ; 3:10, 2:14
~~~

Their common determinant is
\[
P(z)=1-2z^{30}-9z^{48}+z^{60}-6z^{66}-z^{84}.
\]
So the entire *labeled* ring count at order 12, all widths \(n\), is
\[
3+12\,\mathbf1_{3\mid n}+30\,\mathbf1_{15\mid n}
 +2[z^n]\frac{-zP'(z)}{P(z)}.
\]
The simple components have lengths \(1,1,1,3,3,3,3,15,15\); paths between components have no contribution to closed walks. This exact count uses the same log-determinant mechanism as the collision-renewal discussion, but on actual helical trit tapes.

## Order 15: an explicit odd-order free choice

The single branching component has 872 vertices, 943 internal edges, and 71 retained branch vertices. An explicit anchor (ordered block of 15 trits) and two first returns are:
~~~text
anchor 200202201201200
append 202201201200
append 1221222011112220202221200202201201200
~~~
The return lengths are 12 and 37, with distinct first appended letters. Each appended word returns to the anchor through valid helical windows and can follow either choice. This already produces arbitrary independent choices, hence nonperiodic tapes and positive entropy. For the full growth factor, evaluate the 71-vertex compressed matrix at the two rational \(z\) endpoints above. Exact positive-vector inequalities \(B(z)v<v\) at the lower endpoint and \(B(z)v>v\) at the upper endpoint certify the bracket. No double-precision eigenvalue test is used for the bracket.

## Replay

The code checks the two loop witnesses against the physical triangle, proves the compact isomorphism and determinant at 12, and certifies the rational Perron bracket at 15. The largest pass is width 15 of the ternary transfer description (not a physical-ring cutoff).

~~~js
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
function nextTruth(P){
 const N=P.length,H=N/3,Q=new Uint8Array(3*N);
 for(let j=0;j<3*N;j++)Q[j]=f(P[j%N],P[(j/3)|0]);
 return Q;
}
function analyze(P){
 const N=P.length/3,H=N/3;
 const E=new Uint8Array(N),ind=new Uint8Array(N),out=new Uint8Array(N);
 for(let u=0;u<N;u++){
  const b=(u/3)|0;
  for(let a=0;a<3;a++)if(P[u+a*N]===a){E[u]|=1<<a;out[u]++;ind[b+a*H]++;}
 }
 const active=new Uint8Array(N).fill(1),Q=new Int32Array(N);let en=0;
 function remove(u){if(active[u]){active[u]=0;Q[en++]=u;}}
 for(let u=0;u<N;u++)if(!ind[u]||!out[u])remove(u);
 for(let j=0;j<en;j++){
  const u=Q[j],b=(u/3)|0,p=u%H*3,a=(u/H)|0;
  for(let i=0;i<3;i++){
   let x=b+i*H;if((E[u]>>i&1)&&active[x]&&!--ind[x])remove(x);
   x=p+i;if((E[x]>>a&1)&&active[x]&&!--out[x])remove(x);
  }
 }
 const order=new Int32Array(N-en),seen=new Uint8Array(N),ptr=new Uint8Array(N);let nOrd=0;
 for(let u=0;u<N;u++)if(active[u]&&!seen[u]){
  let m=1;Q[0]=u;seen[u]=1;
  while(m){
   const i=Q[m-1],j=ptr[i]++;
   if(j===3){--m;order[nOrd++]=i;continue;}
   const t=((i/3)|0)+j*H;
   if((E[i]>>j&1)&&active[t]&&!seen[t]){seen[t]=1;Q[m++]=t;}
  }
 }
 const tag=new Int32Array(N).fill(-1),C=[];
 for(let i=nOrd-1;i>=0;i--){
  const u=order[i];if(tag[u]>=0)continue;
  let m=1;Q[0]=u;tag[u]=C.length;
  for(let j=0;j<m;j++){
   const v=Q[j],b=v%H*3,a=(v/H)|0;
   for(let k=0;k<3;k++){const x=b+k;if((E[x]>>a&1)&&active[x]&&tag[x]<0){tag[x]=C.length;Q[m++]=x;}}
  }
  C.push([m,0]);
 }
 let cross=0;for(let i=0;i<N;i++)if(active[i]){
  for(let j=0;j<3;j++)if(E[i]>>j&1){const v=((i/3)|0)+j*H;if(active[v]){
   if(tag[i]===tag[v])C[tag[i]][1]++;else cross++;
  }}
 }
 return {N,states:N-en,SCC:C.length,recurrent:C.filter(x=>x[1]).length,branches:C.filter(x=>x[1]>x[0]),cross,E,active,tag,C};
}
const word=(x,h)=>Array.from({length:h},()=>{const v=x%3;x=(x/3)|0;return v;}).join("");
function detail(h,P){
 const {N,E,active,tag,C}=analyze(P),H=N/3,branches=[];
 for(let c=0;c<C.length;c++){
  if(C[c][1]<=C[c][0])continue;
  const V=[],B=[];
  for(let x=0;x<N;x++)if(tag[x]===c){
   const a=[];for(let j=0;j<3;j++)if(E[x]>>j&1){const y=((x/3)|0)+j*H;if(tag[y]===c)a.push([y,j]);}
   V.push([x,a]);if(a.length>1)B.push(x);
  }
  const G=new Map(V),I=new Map(B.map((v,j)=>[v,j]));
  const compressed=B.map(x=>G.get(x).map(([u,k])=>{
   let z=""+k;while(!I.has(u)){const [j,a]=G.get(u)[0];u=j;z+=a;}return [I.get(u),z];
  }));
  let best;
  for(const x of B){
   let L=[];
   for(const [i,a] of G.get(x)){
    const q=[[i,""+a]],S=new Set([i]);let hit;
    for(let j=0;j<q.length&&!hit;j++){
     const [z,p]=q[j];if(z===x){hit=p;break;}
     for(const [b,c] of G.get(z))if(!S.has(b)){S.add(b);q.push([b,p+c]);}
    }
    if(!hit)throw Error("SCC return");L.push(hit);
   }
   L=L.sort((a,b)=>a.length-b.length).slice(0,2);
   if(!best||L[0].length+L[1].length<best.L[0].length+best.L[1].length)best={anchor:word(x,h),L};
  }
  const root=(z)=>{
   let a=Array(B.length).fill(1),v=1;
   for(let j=0;j<600;j++){
    const b=compressed.map(T=>T.reduce((n,[i,p])=>n+a[i]*z**p.length,0));v=Math.max(...b);a=b.map(x=>x/v);
   }return v;
  };
  let a=0.85,b=1;
  for(let i=0;i<42;i++){let m=(a+b)/2;if(root(m)<1)a=m;else b=m;}
  branches.push({size:C[c],compressed:compressed.map(L=>L.map(([i,s])=>[i,s.length])),best,z:(a+b)/2,lambda:2/(a+b)});
 }
 return branches;
}
function determinant(M){
 const n=M.length,D=M.map((r,i)=>Array.from({length:n},(_,j)=>[...(i===j?[[0,1]]:[]),...r.filter(e=>e[0]===j).map(e=>[e[1],-1])]));
 const p=new Map();function walk(row,mask,d,c){
  if(row===n){p.set(d,(p.get(d)??0)+c);return;}
  for(let j=0;j<n;j++)if(!(mask>>j&1)){
   let u=mask>>(j+1),a=c;while(u){a=-a;u&=u-1;}
   for(const [l,r] of D[row][j])walk(row+1,mask|1<<j,d+l,a*r);
  }
 }
 walk(0,0,0,1);
 return [...p].filter(x=>x[1]).sort((a,b)=>a[0]-b[0]);
}
function exact(M,X,Y,mode){
 X=BigInt(X);Y=BigInt(Y);
 const max=Math.max(...M.flatMap(R=>R.map(y=>y[1])));
 const T=M.map(R=>R.map(([j,d])=>[j,X**BigInt(d)*Y**BigInt(max-d)])), denom=Y**BigInt(max);
 let v=Array(M.length).fill(1n);
 for(let i=0;i<1500;i++){
  const w=T.map(row=>row.reduce((s,[j,x])=>s+x*v[j],0n));
  if(w.every((x,j)=>mode==="lt"?x<denom*v[j]:x>denom*v[j]))return i;
  const mx=w.reduce((a,b)=>a>b?a:b,0n);
  v=w.map(x=>1n+x*(10n**20n)/mx);
 }
 return -1;
}
function verifyLoop(h,{anchor,L},P){
 const N=3**h,encode=w=>Array.from(w,Number).reduceRight((a,b)=>3*a+b,0);
 for(const s of L){
  const W=anchor+s;if(!W.endsWith(anchor))throw Error("not closed");
  for(let j=0;j<s.length;j++)if(P[encode(W.slice(j,j+h+1))]!==+W[j+h])throw Error("illegal loop");
 }
 if(L[0][0]===L[1][0])throw Error("no independent first choice");
}
let T=Uint8Array.of(0,1,2);
for(let h=1;h<=15;h++){
 T=nextTruth(T);
 const {states,SCC,recurrent,branches,cross}=analyze(T);
 if(Boolean(branches.length)!==[12,15].includes(h))throw Error("first entropy");
 if(h%2&&h<15&&cross)throw Error("odd wall before 15");
 console.log({h,states,SCC,recurrent,branches,cross});
 if(h===12||h===15){
  const D=detail(h,T);
  for(const a of D)verifyLoop(h,a.best,T);
  if(h===12){
   const P=[[0,1],[30,-2],[48,-9],[60,1],[66,-6],[84,-1]],perm=[1,0,5,4,6,2,3];
   for(const a of D){
    if(!a.compressed.every(x=>x.map(e=>e[1]).sort().join()==="10,14"))throw Error("length choices");
    if(JSON.stringify(determinant(a.compressed))!==JSON.stringify(P))throw Error("det");
   }
   for(let i=0;i<7;i++)for(const [j,l] of D[0].compressed[i])
    if(!D[1].compressed[perm[i]].some(([k,s])=>k===perm[j]&&s===l))throw Error("nonisomorphic");
  }else{
   if(exact(D[0].compressed,91935849,100000000,"lt")<0||exact(D[0].compressed,91935851,100000000,"gt")<0)
    throw Error("Perron bracket");
  }
 }
}
~~~
