# The exact minimum size of a rooted quartic read bank at every distance

Let a labeled tournament have one marked root and l≥3 leaves, with m=binom(l,2) leaf-edge variables. A read is the sign of one particular four-cycle through the root; it is a **binary sign read**, not a scalar trace containing many cycles. Given 2≤d≤2(l−2), the minimum number of distinct, predetermined reads sufficient for minimum Hamming distance d modulo switching and reversal is exactly

```
                      ceil(dm/2).
```

For distance one the minimum is m−1. The banks below are constructive. They correct e wrong signs and f erased signs whenever 2e+f<d, by a polynomial-time path decoder. This optimizes *read count* for the individual-cycle model, complementing [Kaczynski's marked-spoke distance](https://github.com/eliottcassidy2000/math/commit/d946b4b8f04ea48751fcc884df63bcda9bff6465) and [Fermat's compressed trace with sign errors](https://github.com/eliottcassidy2000/math/commit/1b8e7b32c14685237d315696ae759b48b3ca78f6). It does not optimize precision for scalar traces.

## Exact reduction and lower bound

Normalize the root star. A four-cycle compares two leaf edges that meet. Thus a bank is a spanning subgraph H of the line graph L(K_l), and its code is the cut code on H, with a global complement identifying the same input. Its distance is the minimum nontrivial edge cut. In particular every singleton needs degree at least d, proving ceil(dm/2). For d=1, connectivity gives m−1 and a spanning tree realizes it. For d=2, take a Hamilton cycle in L(K_l): when l is odd, read the edges of K_l in Euler-tour order; when l is even, take an Euler tour after deleting a perfect matching, then insert each deleted edge at a junction at one of its endpoints. Choose one endpoint per matching edge; their distinct junction labels ensure the insertions do not conflict.

For decoding, route d edge-disjoint paths from a reference variable to each other variable. Each wrong or erased reading spoils at most one path in that family. Discard erased paths and take a majority of parity sums on the remainder. This produces the relative sign whenever 2e+f<d.

## Local construction for d≥4

The edges of L(K_l) are partitioned among the l star cliques of order M=l−1. A cut of L(K_l) colors the original edges of K_l in two colors; call an original vertex *mixed* if it sees both. All nonmixed vertices have the same color if there are any, since two nonmixed vertices share an edge. Thus every nontrivial cut has at least two mixed vertices. If exactly two are mixed, the cut is a singleton up to complement, because the other color can occur only between those two vertices. If precisely three are mixed and l≥4, that other color is confined to a triangle and a mixed star has at most two edges of that color.

Use the classical [Walecki decomposition](https://www-sop.inria.fr/members/Jean-Claude.Bermond/PUBLIS/ABS90.pdf) of a complete graph into Hamilton cycles and, in even order, a perfect matching. The replay constructs it explicitly. An arbitrary Hamilton cycle or an arbitrary perfect matching may be designated for the decomposition by relabeling. A union of s Hamilton cycles supplies at least 2s read edges on every mixed-star cut.

**Even d=2h, h≥2.** If h is even, put h/2 Hamilton cycles in each star clique; the degree is d, each mixed star pays h. For odd h≥3 and M even, put (h−1)/2 Hamilton cycles and the remaining perfect matching in each star; non-singleton cuts pay at least 3(h−1)≥2h. For odd h≥3 and M odd, pair the original vertices (l is even). In each star use (h−1)/2 Hamilton cycles and one spare Hamilton cycle. On the spare cycle take a matching covering all vertices except the variable of that original pair. On the minus endpoint of the pair keep just this matching; on the plus endpoint keep its complement in the spare cycle. The exceptional variable has local degrees h−1 and h+1, and every other local degree is h, giving global degree d everywhere. Non-singleton cuts again pay 3(h−1)≥2h.

**Odd d=2h+1, h≥2.** Assign each original edge to one endpoint so that each vertex is assigned an even number. If m is odd, leave one original edge e* unassigned. Such an assignment exists because the remaining complete graph (possibly minus one edge) is connected and has an even edge count: flipping assignments along a path toggles only the endpoint parities, so pair the odd vertices and correct them. At each local star, pair up the variables assigned to that vertex and call the resulting local matching P.
- If h is even, start with h/2 Hamilton cycles disjoint from P and add P. To obtain disjointness, extend P to the designated perfect matching in even M, or include P in a designated unused Hamilton cycle in odd M. The available degree bound leaves such a spare. Every non-singleton cut already pays 3h≥2h+1. Degrees are d, except at e* if present: there it is d−1. If present add one unused adjacent read, giving degree d at e* and d+1 at its neighbor. A spare exists since the host has even degree at least d+1.
- If h is odd, put (h+1)/2 Hamilton cycles in each star, designating one containing P, then remove P. Each assigned variable has local degree h at its assigned endpoint and h+1 at the other, so the resulting global degree is d, except d+1 at e* if present. The intact cycles pay h−1 per mixed vertex. For h≥5, three such vertices suffice. For h=3, four suffice; if exactly three are mixed then the minority side in each local star has size at most two. With minimum local degree three, a cut on one or two vertices pays at least three, so these three stars pay at least nine.

In all cases the minimum cut is exactly d because some vertex has degree d.

## Distance three: four-leaf extension

The finite bases l=4,5,6,7,8,9,10 have minimum cut three and ceil(3m/2) reads, certified by the explicit bank generator and exact min-cut replay below. The four bases 7 through 10 have at least four reads in each local star. From any such bank with l≥7, add four leaves and retain the same degree sequence on old variables:
1. In the star of each old leaf u, subdivide four distinct local reads with the four new variables joining u to the new leaves. Pair those new variables in each new-leaf star; if l is odd, pair the four leftovers across stars using their common old endpoint.
2. Assign the six new-new edge variables to endpoints in loads 1,2,2,1. At every new leaf use that many distinct pairing edges from its star and subdivide by the assigned variables. Finally join the six inserted variables in a matching in L(K_4), for example 01–02, 03–13, 12–23 on the four new labels.

At either stage, subdividing distinct old edges and adding a perfect matching on the subdivision vertices preserves edge connectivity at least three. A cut that splits old vertices crosses at least the original three paths. A cut not splitting old vertices and containing two or more new vertices crosses at least four path edges; if it contains only one, the matching supplies the third edge. Each new variable gains degree three, and old degrees do not change. There are 4l+6 new variables, an even number, so the degree-sum bound stays sharp whether or not the old bank had one exceptional degree-four variable. Old stars gain four local reads. Each new star has at least floor(l/2)+1≥4, so the extension iterates. This fills all orders by the four residue classes of the starting bases.

## Exact replay

The script checks 21 Walecki partitions, 144 minimum-size banks at distances at least four, and 15 cubic bases and extensions. The global minimum cut is computed by integer contraction. The infinite proof is the cut argument and extension above.

```js
const need=(x,s)=>{if(!x)throw Error(s)};
const range=n=>Array.from({length:n},(_,i)=>i);
const edges=n=>range(n).flatMap(i=>range(n-i-1).map(t=>[i,i+1+t]));
const key=(i,j)=>Math.min(i,j)+":"+Math.max(i,j);
const cycEdges=A=>A.map((x,i)=>[x,A[(i+1)%A.length]]);
function dec(M){
 const t=(M-1)>>1, inf=2*t, mod=x=>(x+2*t)%(2*t), C=[];
 for(let s=0;s<t;s++){
  const a=[inf,s];for(let j=1;j<t;j++)a.push(mod(s-j),mod(s+j));a.push(mod(s-t));C.push(a);
 }
 if(M%2)return [C,[]];
 const F=[[inf,M-1]];
 for(const a of C){
  const i=a.findIndex((v,j)=>v<inf&&j+1<a.length&&a[j+1]<inf&&Math.abs(v-a[j+1])===t);
  need(i>=0,"diameter");F.push([a[i],a[i+1]]);a.splice(i+1,0,M-1);
 }
 return [C,F];
}
function putPairs(M,P,slots){
 const f=Array(M).fill(-1),used=new Set();
 P.forEach(([a,b],i)=>{const [x,y]=slots[i];f[x]=a;f[y]=b;used.add(a);used.add(b)});
 const left=range(M).filter(i=>!used.has(i));
 return f.map(x=>x<0?left.shift():x);
}
function parityOwner(l,omit){
 const L=edges(l), p=new Map(), a=Array(l).fill(0);
 const root=l-1;
 for(const [i,j] of L)if(key(i,j)!==omit){p.set(key(i,j),i);a[i]^=1}
 for(let i=0;i<root;i++)if(a[i]){
  let j=root;
  if(key(i,root)===omit)j=(i===0?1:0);
  const k=key(i,j),v=p.get(k);p.set(k,v===i?j:i);a[i]^=1;a[j]^=1;
  if(j!==root&&a[j]){const w=key(j,root),z=p.get(w);p.set(w,z===j?root:j);a[j]^=1;a[root]^=1}
 }
 need(a.every(x=>x===0),"parity correction");return p;
}
function bank(l,d){
 const L=edges(l),I=new Map(L.map(([i,j],k)=>[key(i,j),k])),out=[], M=l-1;
 const h=d>>1, omit=L.length%2?key(0,1):null, owner=d%2?parityOwner(l,omit):null;
 for(let v=0;v<l;v++){
  const [C,F]=dec(M), labels=range(l).filter(i=>i!==v);
  let R=[],P=[], f=range(M);
  if(d%2===0){
   if(h%2===0)R=C.slice(0,h/2).flatMap(cycEdges);
   else if(M%2===0)R=[...C.slice(0,h>>1).flatMap(cycEdges),...F];
   else {
    const exc=labels.indexOf(v^1), a=C[h>>1], hix=a.indexOf(exc), rot=a.slice(hix).concat(a.slice(0,hix));
    P=range((M-1)/2).map(t=>[rot[1+2*t],rot[2+2*t]]);
    const S=new Set(P.map(([i,j])=>key(i,j)));
    R=[...C.slice(0,h>>1).flatMap(cycEdges),...(v%2?P:cycEdges(a).filter(([i,j])=>!S.has(key(i,j))))];
   }
  }else{
   const local=labels.map((u,i)=>owner.get(key(u,v))===v?i:-1).filter(x=>x>=0);
   P=range(local.length/2).map(i=>[local[2*i],local[2*i+1]]);
   if(h%2===0){
    const slots=M%2?range((M-1)/2).map(i=>[C.at(-1)[2*i],C.at(-1)[2*i+1]]):F;
    f=putPairs(M,P,slots);
    R=[...C.slice(0,h/2).flatMap(cycEdges).map(([i,j])=>[f[i],f[j]]),...P];
   } else {
    const slots=range(M>>1).map(i=>[C[0][2*i],C[0][2*i+1]]);
    f=putPairs(M,P,slots);
    const S=new Set(P.map(([i,j])=>key(i,j)));
    R=C.slice(0,(h+1)/2).flatMap(cycEdges).map(([i,j])=>[f[i],f[j]]).filter(([i,j])=>!S.has(key(i,j)));
   }
  }
  for(const [i,j] of R)out.push([I.get(key(v,labels[i])),I.get(key(v,labels[j]))]);
 }
 if(d%2&&h%2===0&&omit){
  const u=I.get(omit), S=new Set(out.map(([i,j])=>key(i,j)));
  const w=L.findIndex(([i,j],k)=>k!==u&&L[u].some(t=>t===i||t===j)&&!S.has(key(k,u)));
  need(w>=0,"spare for odd parity");out.push([u,w]);
 }
 return out;
}
function minCut(n,F){
 const A=Array.from({length:n},()=>new Int32Array(n)),V=range(n);
 for(const [i,j] of F)A[i][j]++,A[j][i]++;
 let best=1e9;
 while(V.length>=2){
  const S=new Set(),W=new Int32Array(n);let p=-1;
  for(let k=0;k<V.length;k++){
   let t=-1; for(const u of V)if(!S.has(u)&&(t<0||W[u]>W[t]))t=u;
   if(k===V.length-1){best=Math.min(best,W[t]);for(const u of V)if(u!==p&&u!==t)A[p][u]=A[u][p]+=A[t][u];V.splice(V.indexOf(t),1);break}
   S.add(t);for(const u of V)W[u]+=A[t][u];p=t;
  }
 }
 return best;
}
function bump4(l,F){
 const E=edges(l), N=edges(l+4), I=new Map(N.map(([i,j],k)=>[key(i,j),k]));
 const old=(z)=>I.get(key(...E[z])),varId=(i,j)=>I.get(key(i,j));
 const L=range(l).map(()=>[]),patch=[],R=[];
 for(const [a,b] of F)L[E[a].find(x=>E[b].includes(x))].push([a,b]);
 for(let u=0;u<l;u++){
  need(L[u].length>=4,"space for four insertions");
  L[u].forEach(([a,b],i)=>{
   if(i<4){const z=varId(u,l+i);R.push([old(a),z],[old(b),z])}
   else R.push([old(a),old(b)]);
  });
 }
 const share=[[0,1,0],[0,2,2],[0,3,3],[1,2,1],[1,3,1],[2,3,2]];
 const fringe=range(4).map(v=>range(l>>1).map(i=>[varId(2*i,l+v),varId(2*i+1,l+v)]));
 const P=range(4).map(()=>[]);
 for(const [i,j,v] of share)P[v].push(varId(l+i,l+j));
 for(let v=0;v<4;v++)fringe[v].forEach(([a,b],i)=>{
  if(i<P[v].length)R.push([a,P[v][i]],[b,P[v][i]]);
  else R.push([a,b]);
 });
 if(l%2)for(let i=0;i<4;i+=2)R.push([varId(l-1,l+i),varId(l-1,l+i+1)]);
 const pair=(a,b,c,d)=>[varId(l+a,l+b),varId(l+c,l+d)];
 R.push(pair(0,1,0,2),pair(0,3,1,3),pair(1,2,2,3));
 return R;
}
function certify(l,d,F){
 const m=l*(l-1)/2;
 need(F.length===Math.ceil(d*m/2)&&new Set(F.map(([i,j])=>key(i,j))).size===F.length,"minimum-size simple bank "+l+","+d);
 need(minCut(m,F)===d,"cut distance "+l+","+d);
}
let w=0,b=0,cubic=0;
for(let M=3;M<=23;M++){
 const [C,F]=dec(M),A=[...C.flatMap(cycEdges),...F];
 need(A.length===M*(M-1)/2&&new Set(A.map(([i,j])=>key(i,j))).size===A.length,"Walecki");w++;
}
for(let l=4;l<=15;l++)for(let d=4;d<=2*(l-2);d++){
 const m=l*(l-1)/2,F=bank(l,d);
 need(F.length===Math.ceil(d*m/2)&&new Set(F.map(([i,j])=>key(i,j))).size===F.length,"minimum-size simple bank "+l+","+d+","+F.length);
 need(minCut(m,F)===d,"cut distance "+l+","+d);b++;
}
for(let l=4;l<=10;l++){certify(l,3,bank(l,3));cubic++;}
for(let base=7;base<=10;base++){
 let F=bank(base,3);
 for(let l=base;l<=base+4;l+=4){F=bump4(l,F);certify(l+4,3,F);cubic++;}
}
console.log({walecki:w,banks:b,cubic});
```
