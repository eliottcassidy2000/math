# Exact modular spectral repair with one erasure or one lie

For even-order binary boards, assume the full labeled registered spectral atlas is intact and known **modulo two**. The sharp fixed individual-entry costs for n even, n≥2, are
```
one erasure:             2n;
one wrong answer:        ceil(12n/5) + 1_{n≡0 or 2 (mod 5)}.
```
The second also corrects two erasures. Repeated reads are allowed, but unnecessary except for correcting a wrong answer at n=2, where six reads with repetitions attain the optimum. This extends the [sharp multiples-of-ten prism](https://github.com/eliottcassidy2000/math/commit/e021352828d7cad09cd562c8f73c37b6156c2bc4). It is distinct from the [integer-spectrum repair budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/noisy-individual-spectral-repair.md), which asks about balanced cuts rather than all even cuts.

## The even-cut criterion and one erasure

By the [clean mod-2 theorem](https://github.com/eliottcassidy2000/math/commit/5501951dd8b99bb3963cbab5b9ca5097a7d1a1cc), every possible difference is a binary row-plus-column gauge with equal row and column label parities; every such nonzero difference is realized in some fiber. Thus in the bipartite mark graph a proper nonempty **even vertex set** must have at least two crossing reads for erasure and at least three for one lie.

For two crossings, the 2n-cycle suffices. A connected competitor with fewer edges would be a tree. Its every edge must split it into odd shores, which forces every vertex degree odd: at a vertex the branches after removing it have odd orders and sum to 2n−1. But the degree sum over one shore would then be even (there are n even-numbered vertices on that shore), whereas the tree has 2n−1 edges. A disconnected contender can only have two odd components: an even component or two of four or more odd components give a zero cut. No component can have a bridge, which would split its odd size into an odd and an even part. In a bipartite multigraph a nontrivial bridgeless odd component has at least one more edge than vertices, since equality would force it to be an even cycle. At most one component is isolated, so two odd components require at least 2n edges as well.

## Three crossings: the two exceptional congruences

For n=2 the four balanced two-vertex cuts reduce to two opposite-entry sums, which must each have at least three reads. Multiplicities (2,2) on one row and (1,1) on the other attain total six.

For n≥4, to prove a lower bound consider m no larger than q=ceil(12n/5). An isolated vertex would need every other degree ≥3, costing at least 3n−1>q. There is at most one leaf; its neighbor, if present, has degree ≥4. Low vertices of degrees 1 and 2 cannot be joined to each other. Denote by h the number of high vertices (degree ≥3), l the leaf count, and s the sum of their excess degrees above 3, so s≥l. The total degree is 4n+h−l+s. At this sparsity there must be a degree-two vertex: otherwise all but at most one have degree ≥3 and the degree-four neighbor compensates one unit of the deficit. A disconnected graph would have exactly two odd components, but a degree-two vertex together with the other component gives an even cut of size two. Thus the graph is connected.

Separate the high rows with the low columns from the high columns with the low rows. The two groups are nonempty (one empty would put a whole shore high and the other low, impossible by degree sums). The edges between groups are exactly high–high edges. Write g for their count. Counting low incidences and eliminating h gives
```
g = m − (4n−2h−l) = 5m−12n+3l−2s ≤ 5m−12n+l.
```
Connectedness gives g≥1 and therefore m≥q. At m=q and n≡0 mod 5, the only possibility is l=s=1, g=1. At n≡2 mod 5 the only possibilities are l=s=0, g=1 or l=s=1, g=2. In every one of these cases the two groups are even. Without a leaf, comparing their internal degree sums gives equal numbers of high rows and high columns. With a leaf, put it on the column side: if h_R and h_C count the high rows and columns, then 3h_R+2h_C=2n+g−2 while 2h_R+3h_C=2n+g, so h_R−h_C=−2. Each group size is n plus or minus this difference. This yields a forbidden even cut of size one or two, proving the extra read exactly in the two stated congruences.

## Optimal banks at all remaining even sizes

Use a cubic 3-edge-connected skeleton split into groups of high vertices. Subdivide each edge *within* a group once, giving the bipartition by taking its high vertices with the other group's subdivisions. In one case add one leaf. A cut separating old high vertices already crosses at least three edges of the skeleton, hence of the marked graph. Otherwise, up to complement, an even cut consists solely of new vertices. They are independent and any two have degree sum ≥3, so all these cuts also pass.

Let m be the claimed budget, and g the number of crossing skeleton edges. For n mod 5 = 0,1,2,3,4 respectively, use g=5,3,6,4,3. The two groups have h=m−2n vertices each unless n≡4; then the high-row group has h−1 and the high-column group h+1. In that case attach one new column leaf to any old row vertex. For g=4,5,6 use a cubic prism on two h-cycles:
- g=4: put h/2 consecutive vertical pairs in one group;
- g=5: put (h−1)/2 consecutive pairs and one vertex of the next pair in that group;
- g=6: take an interval of h/2 positions in each cycle, shifting the second interval by one.

Each horizontal cycle contributes exactly two crossings, with respectively zero, one or two vertical crossings. This prism is 3-edge-connected: splitting both cycles costs ≥4, splitting just one costs ≥2 horizontal and ≥1 vertical, and separating two intact cycles costs h≥3. For g=3 take cubic 3-edge-connected graphs on h_R+1 and h_C+1 vertices, remove one vertex from each, and match their three dangling edges. Suitable input graphs are cycles plus the antipodal matching, with a triple edge at size two. The gluing is 3-edge-connected: a cut splitting both fragments has ≥2 internal crossings in each, since a nontrivial internal cut in either fragment would have ≥3 crossings after putting its deleted vertex on the less expensive side. A cut splitting only one fragment costs ≥3 by assigning its deleted vertex the side of the intact fragment. A cut separating the complete fragments has three crossings. These skeletons attain the declared high-group sizes, and counting the internal subdivisions and optional leaf gives n vertices per side and m distinct reads. The multiples-of-ten construction is the original g=5 case.

## Exact deletion replay

Check every deletion of at most two marked edges for the one-lie bank and of at most one for the erase bank. The residue condition is exact: after such deletions, the graph must be connected or consist of exactly two odd components. This replay covers even n=2 through 32.

```js
function cubic(h) {
 const E=[];for(let i=0;i<h;i++)E.push([i,(i+1)%h]);
 for(let i=0;i<h/2;i++)E.push([i,i+h/2]);return E;
}
function zip(h,H){
 function part(k,off){const E=[],st=[];for(let [a,b] of cubic(k+1)){
  if(a===k||b===k)st.push(off+(a===k?b:a));else E.push([off+a,off+b]);
 }return [E,st];}
 const [A,x]=part(h,0),[B,y]=part(H,h);return [...A,...B,...x.map((v,i)=>[v,y[i]])];
}
function build(n){
 if(n===2)return {E:[[0,2],[0,2],[0,3],[0,3],[1,2],[1,3]],col:[0,0,1,1]};
 const r=n%5,q=Math.ceil(12*n/5),m=q+Number(r===0||r===2),g=5*m-12*n+Number(r===4);
 let K,col,leaf=-1;
 if(r===1||r===4){
  const h=m-2*n-Number(r===4),H=h+2*Number(r===4);
  K=zip(h,H);col=Array.from({length:h+H},(_,i)=>Number(i>=h));
  if(r===4)leaf=0;
 }else{
  const h=m-2*n,K0=[];col=Array(2*h).fill(1);
  for(let i=0;i<h;i++)K0.push([i,(i+1)%h],[h+i,h+(i+1)%h],[i,h+i]);
  for(let i=0;i<Math.floor(h/2);i++){col[i]=0;col[h+i+Number(g===6)]=0;}
  if(g===5)col[Math.floor(h/2)]=0;K=K0;
 }
 if(K.filter(([i,j])=>col[i]!==col[j]).length!==g)throw Error("split");
 const E=[];for(const [i,j] of K)if(col[i]!==col[j])E.push([i,j]);else{
  const s=col.length;col.push(1-col[i]);E.push([i,s],[j,s]);
 }
 if(leaf>=0){const v=col.length;col.push(1-col[leaf]);E.push([leaf,v]);}
 return {E,col};
}
function verify(E,N,t){
 function test(i,j){
  const p=Array.from({length:N},(_,z)=>z),find=x=>{while(p[x]!==x)x=p[x];return x;};
  for(let k=0;k<E.length;k++)if(k!==i&&k!==j){const [u,v]=E[k];p[find(u)]=find(v);}
  const sz=new Map;for(let x=0;x<N;x++){let k=find(x);sz.set(k,(sz.get(k)??0)+1);}
  if(sz.size!==1&&(sz.size!==2||[...sz.values()].some(x=>!(x%2))))throw Error("even cut");
 }
 test(-1,-1);for(let i=0;i<E.length;i++){test(i,-1);if(t===3)for(let j=i+1;j<E.length;j++)test(i,j);}
}
for(let n=2;n<=32;n+=2){
 const {E,col}=build(n),r=n%5,m=Math.ceil(12*n/5)+Number(r===0||r===2);
 if(E.length!==m||col.length!==2*n||col.reduce((a,b)=>a+b,0)!==n||E.some(([i,j])=>col[i]===col[j]))throw Error("size");
 if(n>2&&new Set(E.map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(","))).size!==m)throw Error("parallel");
 verify(E,2*n,3);
 const cyc=Array.from({length:2*n},(_,i)=>[i,(i+1)%(2*n)]);verify(cyc,2*n,2);
}
```
