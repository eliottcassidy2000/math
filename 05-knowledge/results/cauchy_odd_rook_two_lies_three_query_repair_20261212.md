# Two lies on odd-by-odd cross-cuts: three repair reads suffice

In a marked m×n binary tournament cross-cut, a rook probe returns the XOR of two cells in the same row or column. Put B=ceil(3mn/2). For odd m,n≥3 with max(m,n)≥11, the unrestricted adaptive two-lie budget lies in **[B+2,B+3]**. The first bank below uses exactly B queries, and its worst-case repair cost is **exactly 3**. It also gives B+3 on an odd-row rectangle with even long side n≥10, where [Shannon's unrestricted lower bound](https://github.com/eliottcassidy2000/math/commit/330d8be23a709c5dd19a49e28f1858ca85aaafe2) makes it exact. These are relative matrices; the common complement bit remains invisible.

This strengthens [Nemenyi's constant-overhead odd-board result](https://github.com/eliottcassidy2000/math/commit/355a63c5aa3998d69da31a35423a1833a62c5a6d) and extends the [Euclid–Shannon three-read decoder](https://github.com/eliottcassidy2000/math/commit/01a0a66f2f901bc585e41a56e178519cdcb7ee87). The new ingredient is a new-row edge cover in the *complement of all old horizontal adjacencies*. A cover in the usual order is not enough: it can make two new vertices and two old ones into a four-cell rival.

## The bank

Orient so n is the long side and m is odd. On the first m−1 rows take a cubic first bank with no triangles or squares and with every cut of size ≤4 isolating a singleton or adjacent pair. It must have a vertical edge in each column and use at most four distinct horizontal neighbors per column over all old rows.

- For m−1≥4, use Euclid's bank: step-one row cycles, alternating adjacent-row matchings, and one antipodal matching in the last column if n is odd. There are two horizontal neighbors per column across all rows.
- For m−1=2, use the twisted row cycles of steps 1 and a, with a a unit other than ±1 mod n, and one vertical edge per column. There are at most four horizontal neighbors. A unit exists by choosing 2 for odd n, n/2−1 for n divisible by four, or n/2−2 otherwise. The two cycles share no column edge, so the bank has girth at least five. Its cuts of size ≤4 splitting both rows have no vertical crossings; then the two rows use the same interval in both cyclic orders. For a step-one interval of size k, the number of +a moves out of it equals min(k,n−k,a,n−a), by intersecting with its translate. Thus a common interval must have one cell on one side. A cut splitting one row pays two horizontal crossings and one vertical crossing per exceptional cell; a cut splitting no rows pays n. This proves the claimed small-cut property and minimum cut three.

Subdivide one old vertical edge in each column with that column's new cell. The subdivided edges constitute a matching. On the n columns form the auxiliary graph joining columns **only if no old horizontal probe joins them**. Its minimum degree is at least n−5≥n/2. It has a Hamilton path: for a longest path of length k in vertices, all neighbors of both endpoints lie on the path, so their neighbor-index sets shifted by one overlap (total size ≥n>k−1), closing a cycle on those k vertices. The graph is connected by minimum degree ≥n/2. If k<n an outside neighbor of the cycle would extend the path. Pair successive vertices along this Hamilton path, and if one remains, attach it to its predecessor. Add that edge cover in the new row. Every new vertex has degree three except one of degree four if n is odd; the old degrees are unchanged. Thus the bank has B edges.

## What small cuts and cycles survive

For any cut, its old projection costs at most the full cut, since each subdivided path linking opposite old shores contributes at least one crossing. A new vertex placed opposite both its old endpoints adds two beyond the old cut, and every cover crossing is extra. Consider a cut of size at most four.

1. If the old projection is empty up to complement, a nonempty exceptional set of k new cells pays at least 2k. So k≤2, with k=2 allowed only if the pair is a component of the cover. A singleton also pays at least one cover edge, hence at least three in total.
2. If the projected small shore is one old vertex, the projected cut costs three. No selected new vertex can have both old endpoints outside. At most one subdivision touches that old vertex, so this shore is a singleton or an incident pair.
3. If the projected small shore is an adjacent old pair, the old cut already costs four. In particular no cover edge can cross, and no subdivided path may add two extra crossings. If the joining old edge was subdivided, its new vertex must be chosen, but then another new vertex must join its cover component, and neither old vertex touches a second subdivision. Impossible. Otherwise choosing any new vertex requires a complete two-vertex cover component, its two subdivisions touching different vertices of the old pair. The joining old edge cannot be a vertical edge (vertical old edges form matchings, so no other vertical edges touch those old endpoints). A horizontal joining edge would link the same two columns as the chosen cover edge, forbidden by construction. Thus the old pair remains an adjacent pair with no new vertices.

The distance is at least three, and every cut of size ≤4 still isolates a singleton or adjacent pair. The bank is triangle- and square-free: cycles avoiding all cover edges expand old cycles or are contained in old edges. A cycle with one cover edge must travel between distinct columns by old edges, and a length-four such cycle would need one old horizontal edge in the forbidden column pair. A cycle with at least two cover edges either lies entirely in the cover (a forest) or needs at least three other edges: a path through the old vertices between different new cells cannot use a common old endpoint, since subdivided edges form a matching.

## Three reads, and the lower bound

Let y be a closest candidate to the first transcript and s≤2 its discrepancy count. A rival cut of size k crossing j discrepancies has discrepancy s+k−2j.

- If s=0, there is no rival.
- If s=1, only degree-three endpoint singletons of the mismatch can be rivals, and they already spent both lies. As in Euclid's decoder, compare each endpoint to a third cell in its row, avoiding the other endpoint. Relative to y the two rival answers are 10 and 01. A 00 accepts y; if a rival pattern appears, repeat its indicated query once. The rival cannot lie and y has spent its final lie if it produced that pattern. Rejecting any unavailable rival can only reduce the cost.
- If s=2, a singleton rival would need to cross both mismatches; a degree-three singleton would then be closer, and a degree-four singleton can occur only at their shared endpoint. Adjacent-pair rivals must join degree-three vertices. For disjoint mismatches there is at most one such pair, since two cross adjacencies would make a triangle or square. For intersecting mismatches, a degree-four shared endpoint allows no pair rival, and a degree-three shared endpoint has just one other neighbor. So in either case at most one rival remains; reask a mismatch once.

Three follow-ups are necessary for this first bank by taking one discrepant edge between old degree-three vertices. The three candidates require at least 3+1+1 transcripts at depth two because y has one lie left and its two rivals have none.

For unrestricted adaptivity on odd N, suppose the total budget were B+1. A truthful path must end at ≥B with minimum degree at least three (else a singleton flip simulates it). If it uses B+1 reads, flip only its last reply. If either endpoint has terminal degree three, that singleton flip and y both explain the changed terminal transcript. Therefore the final read must have both endpoints of degree at least four, so rollback preserves minimum degree three at prefix B. The same conclusion holds if the path already ended there. With degree sum 2B=3N+1, exactly one vertex in that prefix has degree four. Reverse its last reply instead. That query has a degree-three endpoint whose singleton flip fits the altered transcript with at most two lies. The original matrix has one lie left and can imitate the rival on the at-most-one remaining query. Contradiction. This proves at least B+2, but does not decide whether a fully adaptive odd-board strategy can save the last read.

**Why merely delaying one fixed probe does not save the last read.** Withhold an edge dz of the unique degree-four vertex d in the odd bank. In the resulting B−1 fixed probes z has degree two. Let the received word have just one mismatch relative to y, on another edge zv. Then y and the singleton flip z each have one lie left (the latter lies on z's other remaining edge), and the singleton flip v has already spent two. Any depth-three continuation would need at least 4+4+1=9 distinct binary reply strings, but has only eight. An improvement to B+2 cannot just postpone that one fixed probe and adapt after the others.

## Archive ledger

- [March cyclotomic chart](https://github.com/eliottcassidy2000/math/commit/50af0ab0d93cfa406e001b8a82a7505dc54f6e4e): keep the exact cyclic obstruction separate from the norm analogy. Here the step condition is a literal translate count.
- [July short folded-residue sieve counterexample](https://github.com/eliottcassidy2000/math/commit/78c7db73f87ec3d30a9a3b88c22ea0d7a6054936): retaining only some conflict classes can miss an obstruction. Here the auxiliary complement takes the union of *all* old row adjacencies.
- [October colored deletion and symmetry carriers](https://github.com/eliottcassidy2000/math/commit/41a9d96041ca6f970158450972c5295695387e53): retain the actual port map when forgetting the inserted row; its matching property is what controls the lifted cuts.

The transfer is a marked tournament cross-cut incidence code, not an unlabelled tournament invariant, a shtuka construction, or a proof of Gilbreath.

## Exact controls

The program checks all 4,709,045 deletions of four distinct reports on eight templates, including lifted 3×10, 3×11, 5×10, and 5×11. Every smaller cut is caught by extending its deletion set to four; after at most four deletions there cannot be three components because that would require at least five removed edges in a graph with minimum cut three. The original boundary is recomputed for each disconnected control. The replay also checks legality, cost, and absence of triangles or squares. Output tuples (m,n,edges,sets,disconnecting sets):

```
[[2,10,30,27405,570],[2,11,33,40920,693],[3,10,45,148995,1305],[3,11,50,230300,1551],[4,10,60,487635,2340],[4,11,66,720720,2838],[5,10,75,1215450,3675],[5,11,83,1837620,4400]]
```

```js
function bank(m,n){
 const E=[],sub=[],I=(r,c)=>r*n+c, H=Array.from({length:n},()=>new Set());
 const b=m-m%2;
 let a=2;while(b===2&&gcd(a,n)>1)a++;
 function gcd(x,y){return y?gcd(y,x%y):x;}
 for(let r=0;r<b;r++)for(let c=0;c<n;c++){
   const d=(c+(b===2&&r===1?a:1))%n;
   E.push([I(r,c),I(r,d)]);H[c].add(d);H[d].add(c);
 }
 for(let c=0;c<n;c++){
  sub[c]=E.length;
  if(b===2)E.push([I(0,c),I(1,c)]);
  else if(n%2&&c===n-1){for(let r=0;r<b/2;r++)E.push([I(r,c),I(r+b/2,c)]);}
  else for(let r=c%2;r<b;r+=2)E.push([I(r,c),I((r+1)%b,c)]);
 }
 if(m%2){
  const P=[],used=new Set();
  function path(){if(P.length===n)return true;
   for(let c=0;c<n;c++)if(!used.has(c)&&(!P.length||!H[c].has(P[P.length-1]))){
    P.push(c);used.add(c);if(path())return true;used.delete(c);P.pop();
   }return false;
  }
  if(!path())throw Error("cover");
  for(let c=0;c<n;c++){const j=sub[c],[x,y]=E[j],z=I(b,c);E[j]=[x,z];E.push([y,z]);}
  for(let j=0;j+1<n;j+=2)E.push([I(b,P[j]),I(b,P[j+1])]);
  if(n%2)E.push([I(b,P[n-2]),I(b,P[n-1])]);
 }
 return E;
}
function audit(m,n){
 const E=bank(m,n),N=m*n,adj=Array.from({length:N},()=>[]),idx=Array.from({length:N},()=>[]);
 const cut=new Uint8Array(E.length),marks=new Int32Array(N),q=new Int32Array(N);
 E.forEach(([u,v],i)=>{if(u===v||adj[u].includes(v)||u%n!==v%n&&(u/n|0)!==(v/n|0))throw Error("legal");
  adj[u].push(v);adj[v].push(u);idx[u].push(i);idx[v].push(i);});
 if(E.length!==Math.ceil(3*N/2)||adj.some(L=>L.length<3||L.length>4))throw Error("degree");
 for(const [u,v] of E)for(const x of adj[u])if(x!==v)
  if(adj[v].includes(x)||adj[x].some(z=>z!==u&&z!==v&&adj[v].includes(z)))throw Error("girth");
 let tested=0,dis=0;
 function test(){
  tested++;q[0]=0;marks[0]=tested;let end=1;
  for(let p=0;p<end;p++){const x=q[p],L=adj[x],J=idx[x];
   for(let j=0;j<L.length;j++){const y=L[j];if(!cut[J[j]]&&marks[y]!==tested){marks[y]=tested;q[end++]=y;}}
  }
  if(end===N)return;dis++;
  if(Math.min(end,N-end)>2)throw Error("shore");
  let c=0;for(const [u,v] of E)if((marks[u]===tested)!==(marks[v]===tested))c++;
  if(c<3)throw Error("connectivity");
 }
 function go(i,k){if(!k){test();return;}
  for(let j=i;j<=E.length-k;j++){cut[j]=1;go(j+1,k-1);cut[j]=0;}}
 go(0,4);return [m,n,E.length,tested,dis];
}
const results=[[2,10],[2,11],[3,10],[3,11],[4,10],[4,11],[5,10],[5,11]].map(([m,n])=>audit(m,n));
console.log(results);
```
