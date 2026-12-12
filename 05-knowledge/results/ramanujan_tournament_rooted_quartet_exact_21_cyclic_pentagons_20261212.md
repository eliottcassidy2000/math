# Exactly 168 signed rooted quartet reads at 21 nonroot labels

The [unrestricted noiseless quartet table through 20 labels](https://github.com/eliottcassidy2000/math/commit/6759ecd18ec16543b9ac984902f00d8288899a00) extends by one: **168 reads are necessary and sufficient at 21 nonroot labels**, without relays. The comparison partition is especially short to specify: on Z/21Z use all translates of these two pentagons:
```
(0,1,20,2,17) and (0,7,19,8,13).
```
Their undirected difference sets partition 1 through 10 (respectively {1,2,3,4,6} and {5,7,8,9,10}). So their 42 translates partition all 210 comparisons. Keep any four consecutive links in the line cycle of each pentagon as the four signed rooted-quartet reads.

## Lower bound and global verification

The [order-disagreement criterion](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0) requires that no nontrivial union of components of the comparison read graph be a permutation graph on the original labels. In particular every proper component of a successful bank contains at least five comparisons; among five-edge components only the pentagon is non-permutation. At 21 labels there can be at most 42 components, giving at least 210−42=168 reads. A connected bank has no advantage.

The difference partition alone does not certify recovery: a union of pentagons could acquire chords. The exact verifier checks the literal 42 parts, no omission or duplicate edge, then rules out every nonconstant flip assignment using transitive-orientation constraints. In each induced two-edge path, a transitive orientation must point both edges in or both out at its center, since the third edge is absent. This is a parity equation in the orientation bits in label order. The same test is imposed on the complement, with a separate rollback union-find. The verifier adds equations as soon as all three component bits are assigned, and visits **119,236** partial assignments. Only the constant assignment survives modulo complement. The search order speeds up the proof but is not part of the read bank. No sufficiency of the induced-path test is needed.

## A parity lower bound for even orders

There is a general extra cost beyond just checking whether an all-pentagon decomposition is possible. Write N=binom(n,2). For even n, any valid bank satisfies
```
reads ≥ N − floor((N−ceil(n/6))/5).
```
Indeed every original label has odd degree in K_n, so across the comparison components each label must have odd degree in at least one component. A pentagon has none. A non-pentagon has e=5+s edges with s≥1; it is connected as an ordinary graph of comparison edges, since rooted-quartet links only join comparisons sharing a label. It therefore has at most e+1 vertices and, by degree parity, at most 2 floor((e+1)/2) odd vertices. This is at most 6s for every s≥1 (for s=1 at most six, for s≥2 use 6+s≤6s). With c read components, the total excess ∑s=N−5c must be at least ceil(n/6). This gives the bound. In particular the next even order, n=22, needs **at least 186**; no attaining construction at 22 is claimed here.

## An independently found cyclic optimum is genuinely different

[Nemenyi's independent 21-label construction and design amplification](https://github.com/eliottcassidy2000/math/commit/3bfd83f9c46e9f56ddac1a32dda746f281c12cef) uses different seeds. These are not just different coordinates for the same chart. Count unordered pairs of pentagons by the number of labels they share. In order 0,1,2,3 the histograms are (210,378,252,21) for this chart and (168,462,210,21) for Nemenyi's. Thus **there are at least two nonisomorphic cyclic optima**. The coarser histogram over labeled triples (number lying in zero, one or two pentagons) is identical in the two charts: (931,378,21). Keeping the intersections between whole component supports is what distinguishes them.

## Replay

The parity verifier below is Euclid's, with an explicit fixed order of the 42 translates. The two cycles are all the construction needs.

```js
function make(parts,n){
 const g=parts.length,C=Array.from({length:n},()=>Array(n).fill(-1)),E=Array.from({length:n},()=>[]),K=[];
 for(let r=0;r<g;r++){
   const pairs=parts[r].split(" ").map(z=>[parseInt(z[0],36),parseInt(z[1],36)]);
   const seen=new Set(pairs[0]);
   for(let i=0;i<pairs.length;i++)for(const [a,b] of pairs)if(seen.has(a)||seen.has(b)){seen.add(a);seen.add(b);}
   if(pairs.some(([a,b])=>!seen.has(a)||!seen.has(b)))throw Error("not connected");
   for(const [a,b] of pairs){
   if(C[a][b]>=0)throw Error("duplicate");
   C[a][b]=C[b][a]=r;
   }
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if(C[i][j]<0)throw Error("missing");
   E[i][j]=E[j][i]=K.push([i,j])-1;
 }
 return [g,n,C,E,K];
}
function probe(parts, n, cap=50){
 const [g,N,C,E,K]=make(parts,n),tr=Array.from({length:g},()=>[]);
 for(let b=0;b<n;b++)for(let a=0;a<n;a++)for(let c=a+1;c<n;c++)if(a!==b&&c!==b){
   const i=C[a][b],j=C[b][c],k=C[a][c];
   if(i===k||j===k)continue;
   tr[Math.max(i,j,k)].push([E[a][b],E[b][c],i,j,k,(a<b)^(c<b)]);
 }
 function dsu(){
  const P=K.map((_,i)=>i), S=K.map(()=>1),X=new Uint8Array(K.length),U=[];
  function join(a,b,v){
    while(P[a]!==a){v^=X[a];a=P[a];}
    while(P[b]!==b){v^=X[b];b=P[b];}
    if(a===b)return v===0;
    if(S[a]>S[b])[a,b]=[b,a];
    P[a]=b;X[a]=v;S[b]+=S[a];U.push(a);return true;
  }
  function undo(s){while(U.length>s){const a=U.pop(),b=P[a];S[b]-=S[a];P[a]=a;X[a]=0;}}
  return [U,join,undo];
 }
 const [a,A,undoA]=dsu(),[b,B,undoB]=dsu();let visits=0;const result=[],S=new Uint8Array(g);
 function go(k,w){
  visits++;if(k===g){if(w)result.push(Array.from(S).join(""));return result.length>=cap;}
  const as=a.length,bs=b.length;
  for(let bit=0;bit<=(k===g-1?0:1);bit++){
    S[k]=bit;let good=true;
    for(const [i,j,p,q,r,x] of tr[k]){
      if(S[p]&&S[q]&&!S[r]){if(!A(i,j,x)){good=false;break;}}
      if(!S[p]&&!S[q]&&S[r]){if(!B(i,j,x)){good=false;break;}}
    }
    if(good&&go(k+1,w+bit))return true;
    undoA(as);undoB(bs);
  }
  return false;
 }
 go(0,0);return {visits,result};
}

const P=[[0,1,20,2,17],[0,7,19,8,13]], order=[25,15,16,13,14,17,12,11,31,37,23,10,38,24,32,26,9,39,30,36,8,7,2,1,21,29,6,27,40,4,35,5,41,3,33,28,22,34,20,18,19,0];
const full=P.flatMap(p=>Array.from({length:21},(_,i)=>
 p.map((x,j)=>[(x+i)%21,(p[(j+1)%5]+i)%21].sort((a,b)=>a-b)
  .map(a=>a.toString(36)).join("")).sort().join(" ")));
if(new Set(order).size!==42)throw Error("order");
const r=probe(order.map(i=>full[i]),21,1);
if(r.result.length||r.visits!==119236)throw Error(JSON.stringify(r));

function intersections(bases){
 const G=bases.flatMap(p=>Array.from({length:21},(_,i)=>new Set(p.map(v=>(v+i)%21))));
 const H=[0,0,0,0],T=[0,0,0];
 for(let i=0;i<G.length;i++)for(let j=0;j<i;j++)H[[...G[i]].filter(x=>G[j].has(x)).length]++;
 for(let z=0;z<21;z++)for(let y=0;y<z;y++)for(let x=0;x<y;x++)
  T[G.filter(g=>g.has(x)&&g.has(y)&&g.has(z)).length]++;
 return [H,T].map(a=>a.join()).join(";");
}
if(intersections(P)!=="210,378,252,21;931,378,21"||
   intersections([[0,1,3,6,12],[0,4,9,2,10]])!=="168,462,210,21;931,378,21")throw Error("nonisomorphism");
```
