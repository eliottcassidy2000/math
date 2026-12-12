# Exact noisy read banks for the one-observer cross-cut

[Shannon's opposite observer](https://github.com/eliottcassidy2000/math/commit/301d8c31793fd9ea92654e22075bf44302d573ae) reads the XOR of any two cells sharing a row or column of an m×n binary cut. The unavoidable complement ambiguity is retained. For every m,n≥2, all attainable distances in this **individual marked-quartet** model have an exact probe budget. Put N=mn and D=m+n−2. With distinct queries,

    distance 1: N−1
    distance d: ceil(dN/2),   for 2≤d≤D.

Thus two wrong reports require ceil(5mn/2) distinct quartets whenever m+n≥7. For e wrong replies and s erasures, take d=2e+s+1. Neither extra reads in the same model nor this decoder recover the last global bit.

## The cut dictionary and decoding

Regard cells as vertices of the rook graph K_m □ K_n, with one query per chosen edge. The difference between two inputs is a vertex set up to complement, and the differing query positions are exactly its edge cut. Hence the minimum distance is the edge connectivity. For d≥2 every singleton cut forces degree at least d; summing degrees gives the lower bound. A spanning tree is optimal at distance one. No general search over candidate matrices is required to decode: fix a reference vertex. For each cell find d edge-disjoint paths from the reference by unit-capacity flow, take the XOR along each path, and use the majority of the unerased paths. An erased edge disables at most one path and an erroneous edge corrupts at most one. The condition 2e+s<d makes the answer correct simultaneously for every queried cell.

## Explicit optimal banks on every rectangle

Use a cyclic factor of degree a on t labels whenever ta is even: for even degree take a/2 opposite-step pairs including step one; for odd degree add the diametric matching. These factors are connected and have edge connectivity equal to their degree. For completeness, in a connected Cayley graph choose a smallest side A of a minimum cut, with |A| at most half the order. If two translates of A overlap without agreeing, the cut submodularity inequality would make their smaller nonempty intersection attain the same minimum (their union is proper). Thus translates partition the group; the one containing the identity is a subgroup. If h is its size and every vertex there has s≥1 neighbors outside, the minimum cut is hs, while the degree is at most h−1+s≤hs.

**Product factors.** Put an a-regular connected factor on the rows and a b-regular connected factor on the columns. A cut with r split rows and c split columns has at least br+ac edges; a cut with no split rows crosses at least na, and one with no split columns at least mb. These give distance a+b when a,b≥1, since b≤n−1 and a≤m−1. If a,b≥2, every nonsingleton cut (up to complement) has at least a+b+1: when r,c≥1 the only case r=c=1 is a singleton or its complement, and whole-row/whole-column cuts have strictly more than a+b.

* Distance two is a Hamilton cycle: pick cyclically distinct successive incoming/outgoing columns, use a Hamilton path between those terminals in every complete row, and connect consecutive rows at the common terminal. Three column labels suffice for the terminal cycle, or two when the number of rows is even; transpose when necessary. Cut one edge for distance one.
* For both dimensions at least three, take product factors for every feasible d≥4 except when m,n,d are all odd. If both dimensions are odd and d is even, split d into two even degrees in the allowed range. If one dimension is even, its available degrees 2 through side length minus one are consecutive, and fill the remaining degree from the other dimension's allowed values.
* For two rows and odd column count, even d is handled by splicing the two copies of each chosen Walecki cycle. On n=2k+1 columns write the finite vertices modulo 2k and one vertex at infinity. The k Walecki cycles are translates t=0,...,k−1 of the path through infinity and then 0,−1,1,...,−k, returning to infinity. Their consecutive finite edges alternate sums 2t−1 and 2t, so the cycles partition the complete graph; each contains one diametric edge and these chosen edges are vertex-disjoint over the k cycles. For each of d/2 cycles remove that same edge in both rows and add the two vertical endpoint edges, making edge-disjoint spanning cycles. All other d≥3 with two rows use the product with K₂.
* For distance three with an even number of rows and at least three columns, put a Hamilton cycle in every row and a perfect matching of row labels in each column. In the row quotient use pairs of matchings forming a cycle; when the column count is odd, start with that cycle plus its antipodal matching. The latter is 3-edge-connected because a nontrivial two-edge cut of the cycle is an interval and the antipodal matching crosses it. The resulting row quotient has edge connectivity at least n and remains connected after one row is deleted. If no rows are split this settles the cut. Two or more split rows already contribute four. If just one is split, either there is a matching edge between intact rows on opposite sides, or all intact rows lie on the same side and the partial row sends a matching edge across. For two rows use the product instead.

**Odd-by-odd, odd distance.** Orient so m≤n.

* For d≤n use the even-row d-regular construction on the first m−1 rows. It has a vertical edge in each column. Subdivide one such edge per column at the corresponding cell of the last row. In the new row, add a (d−3)-regular cyclic factor reserving unit-step edges, then add an edge cover of that reserved cycle: alternating edges covering all but one vertex, plus one final edge. Each new vertex has degree d except the one with degree d+1. A cut separating old vertices already crosses at least d subdivided paths or untouched old edges. A cut whose smaller occupied side contains only k new vertices has at least 2k crossings to old vertices and at least k(d−2−(k−1)) from the new-row edges when the latter bound is positive. If k≥d/2 the exterior edges suffice; otherwise k(d+1−k)≥d.
* If n<d<D−1, both board dimensions are at least five. Make an even product of degree d−1 using 2≤a≤m−3, 2≤b≤n−3 and exclude the unit step in each factor. Its unused edges include C_m □ C_n. This torus has a Hamilton cycle: take the larger dimension as the outer cycle, and in the smaller cycle take a closed walk of the larger odd length by going once around and padding with backtracks. The successive adjacent terminals prescribe a spanning path in each inner cycle by removing their joining edge. Splice the paths along the outer cycle. Add an edge cover from this reserved Hamilton cycle. The previous product already had every nonsingleton cut of size at least d, and the cover raises the singleton cuts to d. The single surplus degree is unavoidable on an odd board.
* For d=D−1 remove a maximum matching from the full rook graph, using alternating edges of its Hamilton cycle. Every row cut in the remaining graph costs at least n−2 and every column cut at least m−2, since a matching removes at most one edge per vertex in the smaller local shore. If rows and columns both split and the cut is not a singleton up to complement, at least three local lines split, giving at least (n−2)+(m−2)+1=d. If there are no split rows, all n columns split and n(m−2)≥d because m≥3; the other case is symmetric. Singleton degrees are d or d+1.

Every construction reaches the degree-sum lower bound. The finite replay constructs each simple bank and checks its min cut by Stoer–Wagner at all 576 width/distance choices with sides 2 through 9.

**If repeated comparisons are allowed:** for D≥3, sum whole rook banks (each contributes distance D), and use the exact distinct construction for the remainder 2 through D−1. A remainder of 1 instead uses one fewer full bank and banks of distances D−1 and 2. Degree and edge costs still meet the same bound; when N is odd, D is even and at most one summed distance is odd. On a 2×2 board use the four cycle-edge multiplicities. Every pair of cycle edges is a cut, so the two smallest multiplicities must sum to at least d. For even d the optimum is 2d; for odd d it is 2d+1, attained by one floor(d/2) and three ceil(d/2).

The theorem is specific to individual one-observer quartet queries, not the query optimum if one full polynomial may pack many quartets into a single reply.

## Adaptive correction of two lies: three halves of the cell count, plus at most five

[Euler's one-lie adaptive sequel](https://github.com/eliottcassidy2000/math/commit/ffc4ee2cdc918ae027368bfa8fb88bbaf3cf6726) reaches N+log₂N+O(1). With two lies, for even m≥4 and even n≥10 (or transpose), the adaptive worst-case number instead lies in

    3N/2 ≤ A₂(m,n) ≤ 3N/2 + 5.

The lower bound holds on any rectangle, regardless of adaptivity: along a truthful transcript, the counted query graph must have every nontrivial cut of size at least three. Otherwise the input with that cut flipped can give exactly the same transcript with at most two lies, including the same choices of later queries.

For the upper bound, use the cubic bank above with alternate column matchings along the row cycle. Its only cuts of size at most four are single vertices or adjacent pairs, up to complement. Indeed every split row costs at least two. With no split rows the row quotient yields at least n crossings. With one split row, the intact row quotient is a path whose edges each have multiplicity n/2≥5, so all intact rows must share a side; at most two cells in the split row can be on the other side. With two split rows, there can be no vertical crossing. If they are nonadjacent, a split row's two intact neighbors must be on opposite sides to make the row split, forcing the sides to alternate all along that row, which exceeds four crossings. If they are adjacent, the other rows form a connected path and share a side. The exceptional cells are then confined to the alternating columns whose matching joins the two split rows. To have only two crossings per row they must form a single cycle interval, hence at most one cell per row. A disconnected pair would have cut size six, leaving only the stated possibilities.

Start with all 3N/2 cubic queries. Choose a consistent cut-codeword y minimizing its discrepancy count s with the received word; the true input has discrepancy at most two, so one can find y by testing all corrections of size at most two. If s=0 there is no rival, by distance three. If a rival differs on a cut of size k, and that cut crosses j of y's mismatches, its discrepancy is s+k−2j≤2.

* If s=1, a rival can only flip one endpoint of the single mismatching edge, by the cut bound. So there are at most three candidates including y, and at most one lie remains. Ask twice whether the original mismatching edge has y's value. If the answers differ, the remaining lie was spent and at most two truthful candidate queries suffice. If both answers agree with y, finish. Otherwise the answer identifies the two endpoint-flip candidates, and ask one distinguishing query three times. Such a query is literal: compare one endpoint to a third cell on the same row or column, untouched in both candidates. Total at most five extra queries.
* If s=2, both lies were spent and every rival's cut must cross both mismatching edges. Reask either mismatch once to distinguish y from all rivals. If the mismatches are disjoint, any rival flips one endpoint from each, so checking one endpoint of each relative to a fixed cell outside those four positions identifies it. A rook path needs at most two queries per relative check, for at most five extra overall. If the mismatches meet at v, a rival contains v and at most one of its remaining probe neighbors; otherwise it would contain the two other endpoints, which are nonadjacent in the bipartite cubic bank. At most one relative check distinguishes the two possible rivals.

The finite control removes every four-edge set from the 4×10 probe bank; all 2,340 disconnecting choices leave just one vertex or an adjacent pair on the smaller side. It checks the underlying cut claim, not a lower bound on the additive five-query gap.

### Any fixed e≥3: constant overhead when the dimensions admit a regular product

The same method strengthens [Shannon's O_e(√N) additive bound](https://github.com/eliottcassidy2000/math/commit/02f7a4a00e9637e2baa9152f818975dd90c5a7c3) to **O_e(1)** on rectangles with both sides above 2e and with (e+1)mn even. Use an (e+1)-regular product bank with row degree e−1 and column degree two; transpose if the odd factor degree e−1 needs the even side. The no-lie lower bound is again (e+1)N/2, because a cut of size ≤e would let a rival reproduce that whole transcript.

Indeed every cut of size at most 2e has at most floor(2e/(e−1)) split rows and at most e split columns, by the factor cut bound. There is at least one full line of each kind; every full row and full column then belongs to the same side by their intersections. The other side S consists only of cells in the product of the split row and split column sets, so |S|≤3e. Moreover S is connected in the probe graph: if it had two components their individual cuts would each cost e+1. Choose any candidate within e errors of the first transcript. Any rival differs on such a small cut and that cut must contain a mismatching edge of the chosen candidate, or the rival's distance would exceed e. Therefore the whole small side of any rival is within graph distance 3e−1 of one of the at most 2e mismatch endpoints. The union of these balls contains O_e(1) vertices because the starting graph has degree e+1. This concentrates every rival in one bounded set of cells even if the adversary and mismatch locations are arbitrary.

Choose a reference outside the union and re-read the relative values of those cells truthfully, using two rook edges per value and 2e+1 repetitions per edge. If the entire board has no cell outside, its size is already bounded in terms of e and any finite distance-2e+1 multibank suffices for O_e(1) additional reads. This gives an explicit constant-overhead correction scheme. It does not address the case of odd N with even e, or seek a sharp constant as e grows.

### Removing the parity restriction on large rectangles

For every fixed e≥2, when both sides are sufficiently large in terms of e, the adaptive optimum is

    ceil((e+1)mn/2) + O_e(1),

without a parity restriction. This complements [Euler's uniform logarithmic repair bound](https://github.com/eliottcassidy2000/math/commit/8db068c5f54a871149918016a486eaf228bbe2af) on arbitrary shapes and [Parmenides's constant bound for two rows](https://app.slack.com/archives/C0CR5PHT4LR/p1797084067621179). The same truthful-branch singleton argument gives the lower bound with the ceiling.

For e≥4 even and both sides odd, start with the product of degrees 2 and e−2, reserving the unit-step cycle in each dimension. Add the optimal edge cover in their reserved torus as in the fixed construction. This gives the leading cost exactly and distance e+1. Small cuts of size at most 2e have at most floor(2e/(e−2)) split rows and at most e split columns, because even the base product charges those lines. They consequently have a bounded connected minority, and the same bounded-neighborhood repair works.

For e=2 and one side even with the other odd, orient the even side as rows (at least four) and use the cubic matching bank with n≥11 odd columns. There are (n−1)/2 copies of each alternate cycle matching, and the lone antipodal column can be inserted between two consecutive columns. The small-cut proof above changes only when the two split rows are nonadjacent. A split row's two cycle neighbors, if they were on different sides, would force at least n−1 cyclic horizontal crossings: the labels in the n−1 ordinary columns alternate, and inserting the antipodal column cannot decrease their transition count. Thus the cycle neighbors of each split row must share a side. These constraints join the intact row arcs, so the intact rows are all on one side. With no vertical crossings, nonadjacent split rows can then have a minority only in the one antipodal column. Adjacent split rows are handled exactly as before: the ordinary columns matching those rows are nonconsecutive, and the antipodal column cannot match them. So every cut of size at most four still has minority size at most two.

Finally for e=2 and both sides odd, start with the last construction on m−1 rows and subdivide one vertical edge per column, adding an edge cover of the new row. This is the earlier optimal cubic-plus-one bank. A cut of size at most four restricts to an old cut of size at most four (crossing original edges must cross some edge of their replacement path). Choose its side with at most two old vertices, allowing zero. At most six subdivided edges touch these old vertices; each other new vertex on that side uses two crossings to old vertices, so there are at most two further new vertices on that side. The minority is bounded by ten. As its full probe graph has distance three, such a minority is connected. Bounded-neighborhood repair again applies. These last two cases establish constant overhead, not the same explicit additive five as for the even-even brick wall.

```js

const E=(i,j)=>i<j?[i,j]:[j,i];
function factor(n,d,first=1){
 const a=[];for(let i=0;i<n;i++)for(let j=first;j<first+(d>>1);j++)a.push(E(i,(i+j)%n));
 if(d%2)for(let i=0;i<n/2;i++)a.push([i,i+n/2]);
 return a;
}
function product(m,n,F,G){return [
 ...F.flatMap(([a,b])=>Array.from({length:n},(_,i)=>E(a*n+i,b*n+i))),
 ...G.flatMap(([a,b])=>Array.from({length:m},(_,i)=>E(i*n+a,i*n+b)))];}
function cycle(m,n,tori=false){
 if(tori&&m<n)return cycle(n,m,true).map(i=>(i%m)*n+Math.floor(i/m));
 if(!tori&&n===2&&m%2)return cycle(n,m,false).map(i=>(i%m)*n+Math.floor(i/m));
 const a=[];
 if(tori){for(let i=0;i<n;i++)a.push(i);for(let i=n;i<m;i++)a.push((i-n)%2);}
 else for(let i=0;i<m;i++)a.push(m%2&&i===m-1?2:i%2);
 const walk=[];
 for(let i=0;i<m;i++){
  const x=a[i],y=a[(i+1)%m];let l=[x];
  if(tori){const h=(x+1)%n===y?n-1:1;for(let j=1;j<n;j++)l.push((x+h*j)%n);}
  else l.push(...Array.from({length:n},(_,i)=>i).filter(i=>i!==x&&i!==y),y);
  if(l.at(-1)!==y||new Set(l).size!==n)throw Error('row path');
  walk.push(...l.map(v=>i*n+v));
 }
 return walk;
}
const cycleEdges=(A)=>A.map((x,i)=>E(x,A[(i+1)%A.length]));
function cover(walk){
 const r=walk.length,a=[];for(let i=1;i<r;i+=2)a.push(E(walk[i-1],walk[i]));
 if(r%2)a.push(E(walk[r-2],walk[r-1]));return a;
}
function cube(m,n){
 if(m%2||n<3)throw Error('cubic parameters');
 const H=product(m,n,[],factor(n,2));
 for(let j=0;j<n;j++){
  if(n%2&&j===2){
   for(let i=0;i<m/2;i++)H.push(E(i*n+j,(i+m/2)*n+j));
  }else{
   const t=j===0?0:j===1?1:n%2?(j-3)%2:j%2;
   for(let i=t;i<m;i+=2)H.push(E(i*n+j,((i+1)%m)*n+j));
  }
 }
 return H;
}
function evenCycleCoverTwo(n,d){
 const k=(n-1)>>1,out=[];
 for(let t=0;t<d/2;t++){
  const path=[2*k,t];for(let i=1;i<k;i++)path.push((t-i+2*k)%(2*k),(t+i)%(2*k));path.push((t-k+2*k)%(2*k));
  const cyc=cycleEdges(path),f=cyc.findIndex(([a,b])=>b-a===k&&b<2*k);
  if(f<0)throw Error('Walecki antipode');
  const [a,b]=cyc[f];cyc.splice(f,1);
  out.push(...cyc,...cyc.map(([x,y])=>[x+n,y+n]),[a,a+n],[b,b+n]);
 }
 return out;
}
function build(m,n,d){
 if(m%2&&!(n%2)||n===2&&m!==2)
  return build(n,m,d).map(([a,b])=>E((a%m)*n+Math.floor(a/m),(b%m)*n+Math.floor(b/m)));
 if(d===1)return cycleEdges(cycle(m,n)).slice(0,-1);
 if(d===2)return cycleEdges(cycle(m,n));
 if(m===2){
  if(n%2&&!(d%2))return evenCycleCoverTwo(n,d);
  return product(m,n,[[0,1]],factor(n,d-1));
 }
 if(!(m%2)&&d===3)return cube(m,n);
 if(!(m%2&&n%2&&d%2)){
  for(let a=2;a<m;a++)if(!(m%2&&a%2)){
   const b=d-a;if(b>=2&&b<n&&!(n%2&&b%2))return product(m,n,factor(m,a),factor(n,b));
  }
  throw Error('product degrees');
 }
 if(m>n)return build(n,m,d).map(([a,b])=>E((a%m)*n+Math.floor(a/m),(b%m)*n+Math.floor(b/m)));
 if(d<=n){
  const old=build(m-1,n,d),seen=new Set(),out=[];
  for(const [a,b] of old){const j=a%n;
   if(j===b%n&&!seen.has(j)){const z=(m-1)*n+j;out.push(E(a,z),E(b,z));seen.add(j);}
   else out.push([a,b]);
  }
  if(seen.size!==n)throw Error('missing vertical');
  return out.concat(factor(n,d-3,2).concat(cover(Array.from({length:n},(_,i)=>i))).map(([a,b])=>[a+(m-1)*n,b+(m-1)*n]));
 }
 const D=m+n-2;
 if(d===D-1){
  const walk=cycle(m,n),remove=new Set(cover(walk).slice(0,-1).map(e=>e.join()));
  return product(m,n,factor(m,m-1),factor(n,n-1)).filter(e=>!remove.has(e.join()));
 }
 for(let a=2;a<=m-3;a+=2){
  const b=d-1-a;
  if(b>=2&&b<=n-3)return product(m,n,factor(m,a,2),factor(n,b,2)).concat(cover(cycle(m,n,true)));
 }
 throw Error('room for cover');
}
function lambda(N,ed){
 const g=Array.from({length:N},()=>Array(N).fill(0));for(const [a,b] of ed)g[a][b]++,g[b][a]++;
 const V=Array.from({length:N},(_,i)=>i);let best=Infinity;
 while(V.length>1){
  const w=Array(N).fill(0),vis=new Set;let prev=-1;
  for(let j=0;j<V.length;j++){
   let x=-1;for(const v of V)if(!vis.has(v)&&(x<0||w[v]>w[x]))x=v;
   if(j===V.length-1){
    best=Math.min(best,w[x]);for(const v of V)if(v!==x&&v!==prev)g[v][prev]=g[prev][v]+=g[v][x];V.splice(V.indexOf(x),1);
   }else{vis.add(x);prev=x;for(const v of V)w[v]+=g[v][x];}
  }
 }
 return best;
}
let trials=0;for(let m=2;m<=9;m++)for(let n=2;n<=9;n++)for(let d=1;d<=m+n-2;d++){
 const E=build(m,n,d),want=d===1?m*n-1:Math.ceil(d*m*n/2);
 if(E.some(([a,b])=>a===b||(a%n!==b%n&&(a/n|0)!==(b/n|0)))||new Set(E.map(x=>x.join())).size!==E.length||E.length!==want||lambda(m*n,E)!==d)throw Error(JSON.stringify({m,n,d,want,E}));
 trials++;
}
console.log(trials);

function controls(m,n){
 const N=m*n,H=cube(m,n),M=H.length,adj=Array.from({length:N},()=>[]);
 H.forEach(([a,b],i)=>{adj[a].push([b,i]);adj[b].push([a,i]);});
 const hide=new Uint8Array(M),vis=new Uint32Array(N),q=new Uint8Array(N);
 let stamp=0,tested=0,disconnected=0;
 function visit(i,k){
  if(!k){
   tested++;stamp++;
   let max=0,components=0;
   for(let s=0;s<N;s++)if(vis[s]!==stamp){
    components++;let a=0,b=1;q[0]=s;vis[s]=stamp;
    while(a<b)for(const [y,j] of adj[q[a++]])if(!hide[j]&&vis[y]!==stamp){vis[y]=stamp;q[b++]=y;}
    max=Math.max(max,b);
   }
   if(components>1){disconnected++;if(components!==2||max<N-2)throw Error('small nonlocal cut');}return;
  }
  for(let j=i;j<=M-k;j++){hide[j]=1;visit(j+1,k-1);hide[j]=0;}
 }
 visit(0,4);return {N,M,tested,disconnected};
}
console.log(controls(4,10));

```
