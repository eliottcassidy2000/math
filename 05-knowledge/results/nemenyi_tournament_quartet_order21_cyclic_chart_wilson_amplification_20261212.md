# A sharp cyclic quartet chart at 21 labels and a denser design amplification

The [exact zero-noise table through twenty labels](https://github.com/eliottcassidy2000/math/commit/6759ecd18ec16543b9ac984902f00d8288899a00) extends one step: **21 nonroot labels require exactly 168 signed rooted-quartet reads** in the all-one determinant fiber, up to global reversal. The chart uses just two cyclic seed pentagons. With block designs it also gives, for all sufficiently large \(m\), an upper bound of
\[
\frac{169}{210}\binom m2+O(m)
\]
reads, improving the [eleven-label affine amplification](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). The asymptotic coefficient is about 0.80476, against the 0.8 lower coefficient. This concerns the transitive determinant fiber and no noise.

## Two cyclic seeds, all 42 components

On \(\mathbb Z/21\), use the cyclic pentagons
\[
(0,1,3,6,12),\qquad (0,4,9,2,10).
\]
Their unsigned cyclic edge differences are \(1,2,3,6,9\) and \(4,5,7,8,10\). Together the 42 translates partition the 210 unordered comparisons: for odd modulus, the translates of an edge of one unsigned difference cover that entire difference class without duplication. Read four edges of the comparison-line graph inside each pentagon, connecting its five comparison variables.

If two orders give the same reports, their disagreement graph is a permutation graph whose comparison bits are constant within each pentagon. Both it and its complement must admit a transitive orientation. The replay uses [Euclid's rollback orientation test](https://github.com/eliottcassidy2000/math/commit/6759ecd18ec16543b9ac984902f00d8288899a00) on the cyclic construction. It branches on all pentagon bits, fixing the last one to zero up to complement. Each induced two-edge path forces the two edges at the center both inward or both outward. If those XOR implications contradict each other in the graph or complement, reject the whole branch. The exact replay visits 429,100 partial assignments and leaves no nonconstant union. The criterion is only used as a necessary condition, so no sufficiency assumption about the orientation test is needed.

For the lower bound, each proper comparison component needs at least five edges, since any graph with at most four edges is a permutation graph. There are at most \(210/5=42\) components, requiring \(210-42=168\) readers. A connected bank needs at least 209, so it cannot improve the construction.

## A simple linear correction in even order

Write \(N=\binom m2\) and \(c\) for the number of comparison components. For even \(m\ge6\) one always has
\[
N-5c\ \ge\ \lceil m/6\rceil,\qquad
\#\text{reads}\ \ge\ N-\left\lfloor\frac{N-\lceil m/6\rceil}{5}\right\rfloor .
\]
Here when a bank is connected the inequality is immediate; otherwise every five-edge component is a pentagon by [the small permutation-graph classification](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). Its degrees are all even. Each exceptional connected comparison component with \(e\ge6\) edges contributes at most \(6(e-5)\) odd-degree labels: for \(e=6\) it has at most seven labels and an even number of odd degrees; for \(e\ge7\) already \(e+1\le6(e-5)\). Since \(K_m\) has odd degree at all \(m\) labels, every label must be odd in at least one exceptional component. Summing yields the bound. In particular at 22 labels the lower bound is 186 rather than the uncorrected 185; no matching 22-label construction is claimed here.

## Amplify by block designs

A Steiner \(2\)-\((m,21,1)\) design partitions the comparison pairs into 21-label blocks. On each block put a copy of the 168-read chart. The promise forces all comparison bits of a possible difference of orders to agree within that block, because restriction to any subset of labels again gives two total orders. The block-intersection graph is connected: given disjoint blocks choose one point from each, and the unique block through that pair meets both. On each edge of a spanning tree of this intersection graph add a single cross-block report. This is legal: use a comparison from each block incident to their shared point. It equates the two subset flips. There is no need to make the same distinguished pentagon meet all neighbors of a block.

For \(B=N/210\) blocks, the exact count of the resulting bank is \(168B+B-1=169B-1\). [Wilson's design-existence theorem](https://ir.cwi.nl/pub/13078/13078D.pdf) gives such a design for all sufficiently large \(m\) satisfying \(20\mid(m-1)\) and \(420\mid m(m-1)\). For arbitrary sufficiently large order start with the largest \(m'\le m\) congruent to 1 mod 420. At most 419 labels remain. Attach each new–old comparison to an incident old comparison, and then each new–new comparison to an incident new–old comparison. One report per added comparison suffices to fix all those difference bits to the same global flip. The additional cost is \(O(m)\).

## Replay

The verifier is the rooted-component implication scan in the earlier table, applied here to the two-seed cyclic design. It verifies the comparison partition as well as exclusion of every nonconstant difference. No search over alternative designs is needed to use the chart.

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

const n=21, bases=[[0,1,3,6,12],[0,4,9,2,10]];
const d=bases.flatMap(c=>c.map((x,i)=>{const y=c[(i+1)%5],z=Math.abs(x-y);return Math.min(z,n-z);}));
if(d.sort((a,b)=>a-b).join()!=="1,2,3,4,5,6,7,8,9,10")throw Error("difference family");
function edge(a,b){return [Math.min(a,b),Math.max(a,b)].map(x=>x.toString(36)).join("");}
const blocks=Array.from({length:n},(_,t)=>bases.map(c=>c.map((x,i)=>edge((x+t)%n,(c[(i+1)%5]+t)%n)).join(" "))).flat();
const r=probe(blocks,n,1);
if(blocks.length!==42||r.result.length||r.visits!==429100)throw Error("certificate");
console.log({labels:n,comparisons:210,components:42,reads:168,searchNodes:r.visits});```
