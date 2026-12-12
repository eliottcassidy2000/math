# Product-and-subdivision certificates for noisy quartet banks

[Shannon's opposite observer](https://github.com/eliottcassidy2000/math/commit/301d8c31793fd9ea92654e22075bf44302d573ae) measures the XOR of any two cross cells in one row or column using one marked quartet. We count the minimum **distinct** fixed quartet reads that recover the cross-cut modulo its unavoidable simultaneous complement, despite up to e wrong reads and f erasures. The observer and probe interface are fixed; the lower bound is not about adaptive protocols or other four-port experiments.

Put N=mn and k=2e+f+1. For N≥2, the exact minimum is **N−1 if k=1**, and **ceil(kN/2) if 2≤k≤m+n−2**. Beyond that range it is impossible without repeating probes or changing the interface. For instance a 7×9 cross-cut takes 95 distinct probes to correct one arbitrary error and 158 to correct two. For N=1 no reads are needed because there is only one complement class.

The fixed-bank threshold was also obtained concurrently by [Nemenyi](https://github.com/eliottcassidy2000/math/commit/63dcfe04038c19978b6ec4a2a0c3e1072033a952); [Euler](https://github.com/eliottcassidy2000/math/commit/ffc4ee2cdc918ae027368bfa8fb88bbaf3cf6726) treats repetitions and adaptive single-error reads. The constructions here use a different operation: delete a matching from a thicker product, or enlarge a cubic bank by subdivisions that preserve every old cut. The product argument also separates minimal disagreements from all non-singleton disagreements.

## From reads to cuts

Represent the bank as a spanning subgraph of the rook graph K_m □ K_n. If two assignments differ on a cell set S, their reports differ exactly on δ(S), the selected edges crossing S. Thus the code on complement classes has distance equal to the edge-connectivity of the probe graph. Distance at least 2e+f+1 is necessary and sufficient: erase up to f coordinates of a smallest difference and split the remaining disagreements between the two possible transmitted words for necessity. If edge-connectivity is at least k, after erasures find 2e+1 edge-disjoint paths from an anchor to each cell by unit-capacity flow; a majority of path XORs recovers that cell relative to the anchor. At most e paths in each bundle can contain an error. The tree bound for k=1 and the minimum-degree bound for k≥2 give the claimed lower bounds.

## Building optimal spanning subgraphs

Write m≤n, d=m+n−2. A cyclic factor of order q and even degree 2r uses steps ±1,...,±r; a factor of even order can add its antipodal step to achieve odd degree. Each such factor with degree at least two is connected. Any connected vertex-transitive graph of degree b has edge-connectivity b: take a smallest side of a minimum cut, of size s≤N/2. Two translates are disjoint or equal, because submodularity with a nonempty intersection and proper union would give a smaller minimum side. Thus translates partition, and the internal degree is constant within the chosen side. Its cut is at least s max(1,b−s+1), which is at least b. This applies also to the connected Cartesian products below.

For k=1 use a spanning path. For k=2 use a Hamilton cycle: choose cyclic endpoints for the rows with successive endpoints different, using alternating columns 0,1, and a third column at the last endpoint when m is odd. In each row take a Hamilton path between its two prescribed endpoints and connect them vertically to the next rows. For m=1 use [Harary's minimum-size k-connected graphs](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/), since every pair is available. For k=d take the whole rook graph.

**Both dimensions at least three, even k≥4.** Take a product of two even-degree cyclic factors of degrees a,b≥2 summing to k, with a≤n−1 and b≤m−1. These splits cover every non-maximal even k: rounding each factor's capacity down to even loses at most two in total. This is k-regular and k-edge-connected.

**Both dimensions at least three, odd k≥5.** Use a product of even degrees a,b with a≥4, b≥2, a+b=k+1, except that for k=d−1 we may simply start with both factors complete. In the non-endpoint cases a split exists by taking the largest even a≤min(n−1,k−1), since n≥m. Delete a matching along this spanning row snake: in row i visit columns i,i−1,...,i+1 modulo n and then move vertically to row i+1. Delete edges joining consecutive pairs of vertices in the snake order, leaving just its last vertex unmatched if N is odd. Each row loses a matching of unit edges. If n is even no vertical edge is deleted; if n is odd the vertical deletions are at distinct columns 1,3,..., since m≤n. Each column therefore loses at most one edge.

For an even degree a≥4, a cyclic factor minus any matching of unit edges has edge-connectivity at least a−1. Here is a cut proof. If a nondeleted unit edge crosses and steps 2,...,a/2 form a connected factor, that factor contributes at least a−2 and the unit edge finishes the bound. The steps are connected when a≥6 (steps 2,3), or when a=4 and n is odd (step 2). If all unit transitions are deleted, transitions form a matching, so each constant run has length at least two. Step 2 then contributes twice the number of transitions, at least four. For a≥8, the remaining steps 3,...,a/2 form a connected factor (steps 3,4), contributing at least a−4. For a=6, step 3 contributes at least two: otherwise the cut is invariant under step 3, and a nonconstant period-three word has a singleton run. For a=4 with n even, the step-2 graph consists of two cycles. If its cut is at least four, we are done. If its cut is two, one parity class is constant and only the other is partial. Replacing the set by its complement if necessary, any selected vertex then has two unit edges crossing, at least one not deleted. If its cut is zero, the only nontrivial cut is between parity classes, with at least n/2≥3 surviving unit edges.

Thus every partial row contributes at least a−1 and every partial column at least b−1. For the complete-factor endpoint, the same bounds hold because a clique minus a matching has minimum cut at least its original degree minus one (a split of sizes t and q−t loses at most min(t,q−t) edges). If both types of partial fibers occur, they number at least three altogether except for singleton sides: with just one partial row and column, all other rows must have the same membership, and the lone exceptional cell lies in their intersection. Therefore the cut has ≥a+b−1 edges, also true at a singleton by the degrees. If there is no partial row, all n columns are partial, giving n(b−1)≥a+b−1 because a≤n−1; the other case is symmetric. This proves the odd-degree construction reaches k with exactly ceil(kN/2) edges.

**Two rows, k≥3.** If n is even or k odd, use K_2 times a connected degree-(k−1) cyclic factor on n sites. Otherwise n is odd and k even. Start with the degree-k cyclic factor on each row and all rungs. Delete the unit matching (0,1),(2,3),... in both rows and the rung at the unmatched column. Each row retains the connected degree-(k−2) factor on steps 2,...,k/2 (step 2 generates since n is odd). If both rows are partial, the cut has ≥2(k−2)≥k edges; if neither is partial it has n−1≥k rungs. For one partial row complement the cut if necessary so the selected cells lie entirely in that row. If it has at least three cells, add at least two rungs to the row's k−2 edges; if at most two, the degree-k bound gives at least k.

**Degree three on larger rectangles.** Use a small graph with the same dimension parities and add rows or columns in pairs. For odd-by-odd start with 3×3, deleting the snake matching or the matching shown in the replay from the full rook graph; the complete-factor cut argument above applies with a=b=2. For both even use the 2×4 prism. For mixed parity use 4×3 (or transpose), four row triangles with the three different perfect matchings of the four rows as rungs in the three columns. Two partial rows contribute at least four. With no partial row the contracted rung graph is K_4. With one partial row, either the other rows differ and supply a crossing rung among themselves, or the partial row has a vertex on the opposite side and its rung crosses. This verifies the mixed base.

To add two columns, replace a horizontal edge in each row by a path through its two new cells, then pair the rows by adding the corresponding new vertical edges. If the number of rows is odd, reserve one row possessing two horizontal edges; subdivide one edge with each new cell instead and join the two new cells horizontally. The same operation adds rows with the axes exchanged. Every matching edge between new vertices pairs subdivisions of **different** old edges. Such an insertion preserves 3-edge-connectivity: a cut meeting both sides on the old vertices loses none of the crossings of the old paths, and a cut containing only new vertices on one side has at least three crossings. Apply one insertion at a time. Each new fiber has at least one usable edge from the matching, and an old fiber with two remains available for the odd-size step whenever needed. All old degrees are unchanged; both new vertices have degree three. The base recipe ensures the old special row and column needed in each odd-size step have two edges, including after the other dimension is grown. Thus the only degree-four vertex is the one inherited from the odd-by-odd base, where N is odd.

## Isolating the smallest disagreements

The odd-distance construction gives more than a worst-case budget. Whenever both product degrees are at least four, every cut whose two shores have at least two cells has size at least **k+2**. With partial rows and columns, three partial fibers cost at least (a−1)+(b−1)+min(a−1,b−1)≥k+2. Whole-row and whole-column cuts have the same bound by the displayed product estimates, since n(b−1)−k=(n−1)(b−1)−a≥(n−1)(b−2), and similarly for columns. Therefore report differences of weight k or k+1 come only from singleton flips (modulo complement); exactly N, or N−1 if N is odd, have weight k. For example use a 5×7 rectangle and cyclic factors of degree four in both dimensions. Deleting its 17 matching edges gives an optimal 123-read bank at distance seven. Its 34 weight-seven disagreement words and unique weight-eight word are all single-cell flips; any other alteration changes at least nine reads. The unthinned even product with a,b≥2 also separates singletons by at least min(a,b) above k, by using the full a and b fiber bounds.

## Exact finite replay

The code constructs every bank on rectangles with both widths from 2 through 11, checks all edges are legal and the bank has the claimed size (1,100 instances), and computes its exact global minimum cut by maximum-adjacency contraction. The graph-level proof covers all sizes; the code does not use the cut classification itself.

```js

const key=(a,b)=>a<b?a+','+b:b+','+a;
function design(m,n,k){
 if(m>n)return design(n,m,k).map(([a,b])=>[a%m*n+Math.floor(a/m),b%m*n+Math.floor(b/m)]);
 const N=m*n,d=m+n-2;
 if(!(m>=2&&k>=1&&k<=d))throw Error('range');
 const E=new Map(), at=(r,c)=>r*n+c;
 const add=(a,b)=>E.set(key(a,b),[a,b]), del=(a,b)=>{if(!E.delete(key(a,b)))throw Error('missing '+[m,n,k,a,b]);};
 const f=(v,g)=>Array.from({length:Math.floor(g/2)},(_,i)=>i+1).concat(g%2?[v/2]:[]);
 function product(a,b){
  for(let i=0;i<m;i++)for(let j=0;j<n;j++){
   for(const s of f(n,a))add(at(i,j),at(i,(j+s)%n));
   for(const s of f(m,b))add(at(i,j),at((i+s)%m,j));
  }
 }
 const snake=Array.from({length:N},(_,x)=>{const i=Math.floor(x/n),j=x%n;return at(i,(i-j+n)%n);});
 const removeSnake=()=>{for(let i=1;i<N;i+=2)del(snake[i-1],snake[i]);};
 function cubic(){
  const M=m%2?3:(n%2?4:2), B=n%2?3:4;
  const cycle=(r)=>{for(let j=0;j<B;j++)add(at(r,j),at(r,(j+1)%B));};
  if(M===3&&B===4){
   for(let j=0;j<4;j++)for(let i=0;i<3;i++)add(at(i,j),at((i+1)%3,j));
   const P=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
   for(let i=0;i<3;i++)for(const [x,y] of P[i])add(at(i,x),at(i,y));
  }else for(let i=0;i<M;i++)cycle(i);
  if(M===2){for(let j=0;j<B;j++)add(at(0,j),at(1,j));}
  if(M===3&&B===3){
   for(let j=0;j<3;j++)for(let i=0;i<3;i++)add(at(i,j),at((i+1)%3,j));
   for(let i=0;i<3;i++)del(at(i,0),at(i,1));
   del(at(0,2),at(1,2));
  }
  if(M===4){
   const P=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
   for(let j=0;j<3;j++)for(const [x,y] of P[j])add(at(x,j),at(y,j));
  }
  function grow(rows,height,width){
   const get=rows?(r,c)=>at(c,r):at;
   for(let i=0;i<height;i++){
    const fiber=[...E.values()].filter(([a,b])=>rows?a%n===i&&b%n===i:Math.floor(a/n)===i&&Math.floor(b/n)===i);
    const p=get(i,width),q=get(i,width+1);
    const [a,b]=fiber[0];del(a,b);add(a,p);
    if(height%2&&i===0){
     const [x,y]=fiber[1];del(x,y);add(p,b);add(x,q);add(q,y);add(p,q);
    }else{add(p,q);add(q,b);}
   }
   for(let i=height%2;i<height;i+=2)for(let j=width;j<width+2;j++)add(get(i,j),get(i+1,j));
  }
  for(let b=B;b<n;b+=2)grow(false,M,b);
  for(let a=M;a<m;a+=2)grow(true,n,a);
 }
 if(k===1){for(let i=1;i<N;i++)add(snake[i-1],snake[i]);}
 else if(k===2){
  const b=Array.from({length:m},(_,i)=>i%2);
  if(m%2)b[m-1]=2;
  for(let i=0;i<m;i++){
   const s=b[i],t=b[(i+1)%m],path=[s,...Array.from({length:n},(_,j)=>j).filter(x=>x!==s&&x!==t),t];
   for(let j=1;j<n;j++)add(at(i,path[j-1]),at(i,path[j]));
   add(at(i,t),at((i+1)%m,t));
  }
 }else if(k===d)product(n-1,m-1);
 else if(m===2){
  if(n%2===0||k%2)product(k-1,1);
  else{product(k,1);for(let i=0;i<2;i++)for(let j=1;j<n;j+=2)del(at(i,j-1),at(i,j));del(at(0,n-1),at(1,n-1));}
 }else if(k===3)cubic();
 else if(k===d-1&&k%2){product(n-1,m-1);removeSnake();}
 else{
  const K=k+(k%2);let a=Math.min(n-1-(n%2===0),K-2);
  const b=K-a;
  if(!(a>=2&&b>=2&&b<m&&a%2===0&&b%2===0&&(!(k%2)||a>=4)))throw Error('split '+[m,n,k,a,b]);
  product(a,b);if(k%2)removeSnake();
 }
 return [...E.values()];
}
function mincut(n,E){
 const w=Array.from({length:n},()=>Array(n).fill(0)),u=Array.from({length:n},(_,i)=>i);let ans=Infinity;
 for(const [a,b] of E)w[a][b]=w[b][a]=1;
 while(u.length>1){
  const a=Array(n).fill(0),seen=new Set;let prev=-1;
  for(let i=0;i<u.length;i++){
   let v=-1;for(const h of u)if(!seen.has(h)&&(v<0||a[h]>a[v]))v=h;
   if(i+1===u.length){
    ans=Math.min(ans,a[v]);for(const j of u)if(j!==v&&j!==prev)w[j][prev]=w[prev][j]=w[prev][j]+w[v][j];
    u.splice(u.indexOf(v),1);break;
   }
   seen.add(v);for(const j of u)a[j]+=w[v][j];prev=v;
  }
 }
 return ans;
}
let cases=0;
for(let m=2;m<=11;m++)for(let n=2;n<=11;n++)for(let k=1;k<=m+n-2;k++){
 const E=design(m,n,k),d=mincut(m*n,E);
 if(E.length!==(k===1?m*n-1:Math.ceil(k*m*n/2))||d!==k||
  E.some(([a,b])=>a===b||(Math.floor(a/n)!==Math.floor(b/n)&&a%n!==b%n)))throw Error([m,n,k,E.length,d]);
 cases++;
}
console.log(cases+' exact min-cut checks');
```
