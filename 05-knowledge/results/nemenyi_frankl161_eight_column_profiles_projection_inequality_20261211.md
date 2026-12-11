# Frankl 161: eight active columns force a perfect matching

Continue the [nine- and ten-column exclusions](https://github.com/eliottcassidy2000/math/blob/ff09afec9af892ebecf772f7e8aa89ed081cb781/05-knowledge/results/nemenyi_frankl161_rank_four_large_support_exclusion_20261211.md) in the seven-edge, rank-three-floor projection, with exactly two degree-77 witnesses and the antichain shell. Let \(g\ge14\) be the projected ground size. Use \(\Gamma\) for the graph of exterior pairs from joint-witness four-sets, \(\mathcal L\) for its nonempty unions of edges, and \(L=|\mathcal L|\).

**Result.** If \(\Gamma\) has eight active vertices, it must be **four disjoint edges**. Both connected-piece alternatives at that support are inconsistent with 154 projected rows. The proof adds a projection inequality to the whole-fiber signature count; it does not exclude the surviving matching or establish a new universal bound.

## 1. Three eight-vertex candidates

The shell and forced three-layer edge table are disjoint and give the spare witness budget \(s=78-g-2L\). Thus \(L\le32\). An inclusion-minimal spanning edge cover is a star forest with four or five edges; six would give at least 63 distinct nonempty unions.

- A four-edge cover is a perfect matching. Add one cross edge; this gives a four-vertex path and two untouched edges, with \(L=7\cdot2^2-1=27\). A second cross edge between the two untouched edges creates at least seven new unions by freely adjoining path unions, including the empty choice. One between the path and an untouched edge creates at least six new unions: use it alone, add the untouched edge, or add a path edge reaching a new vertex; each retains an incomplete trace in a component and can be copied with the other untouched edge. A chord inside the path creates at least two new masks there (the chord and a new three-vertex union), copied over four choices outside it. Each second-edge case overspends \(L\le32\).
- A five-edge cover has component sizes \(4,2,2\) or \(3,3,2\) and \(L=31\). Any extra edge creates a new mask on at most two components, which can be copied with or without an untouched component edge. This gives at least 33 masks, forbidden. The \(4,2,2\) star's center belongs to 28 edge-union masks, spending \(3\cdot28=84\) incidences, above the degree cap. This leaves the two two-edge paths and one single edge.

Thus the only candidates besides the matching are \(P_4+2K_2\) and \(2P_3+K_2\), with \(L=27\) and 31.

## 2. Projection bound on exceptional witness-free rows

Let \(V\) be the exterior ground, \(I\) its inactive part, and \(X\) the extra exterior masks common to both singleton witness fibers. Then \(|X|\le s\), and for every witness-free row \(A\) and edge \(e\) the mask \(A\cup e\) lies in \(\mathcal L\cup\{V\}\cup X\). At most \(L-|E|+2\) witness-free rows are ordinary: empty, an edge union of size at least three, or the full exterior. If a nonordinary \(A\) contains an edge \(e\), then \(A=A\cup e\) implies \(A\in X\), so there are at most \(s\) such rows.

It remains to bound nonordinary \(A\) whose active trace is independent in \(\Gamma\). Both candidates in question have maximum independent-set size two **within each connected component**. Fix a matching \(e_1,\ldots,e_m\) in \(\Gamma\). For every one of these independent rows, all \(A\cup e_j\) lie in \(X\):
- If \(A\) has a nonempty proper inactive trace, all joins preserve it.
- If the inactive trace is full, each join misses part of a different matching edge, so it cannot equal \(V\).
- With no inactive trace, \(A\) has rank at least three and therefore meets at least two components. Each join with a single edge leaves an isolated vertex in another component, and the result is not an edge union.

Moreover \(A\cup e_j\) contains precisely \(e_j\) among the designated matching edges. Partition these outputs into disjoint bins \(X_j\) indexed by that unique edge. Each \(X_j\) is a projection of the independent rows, forgetting coordinates of \(e_j\). If there are \(B\) such rows, then
\[
 B^{m-1}\le\prod_{j=1}^m |X_j|
 \quad\text{and}\quad \sum_j |X_j|\le s.
\]
For a short proof, take a uniform row and expand each projected entropy by the chain rule in the same coordinate order. Conditioning on fewer earlier coordinates only increases each term. Each coordinate survives in at least \(m-1\) projections, so the sum of projection entropies is at least \((m-1)\log B\); each is at most \(\log |X_j|\). An empty bin forces \(B=0\).

## 3. Exclude the two alternatives

For \(P_4+2K_2\), take the four-edge perfect matching. Here \(s=24-g\le10\), so \(\prod_j|X_j|\le2\cdot2\cdot3\cdot3=36\) and \(B\le3\). The entire projection is bounded by
\[
 (81+g+1)+2s+(27-5+2)+s+3=109+g+3s\le153.
\]
The terms count forced rows and shell, extra witness-bearing rows, ordinary witness-free rows, nonordinary rows containing an edge, and nonordinary independent rows. The maximum is at \(g=14\).

For \(2P_3+K_2\), use a matching of size three. Here \(s=16-g\le2\), so one bin is empty and \(B=0\). The same count gives \(122+g+3s\le142\). Both totals contradict 154.

## Independent graph census

Start from each spanning star-forest partition, add edges until the union count exceeds 32, then screen vertices producing more than 25 edge-union masks. Labels duplicate some profiles; this independently bounds the possible (edge count, union count) pairs.

~~~js
function forests(n){
 const out=[];
 function go(left,min,L){
  if(!left){const E=[];let i=0;for(const q of L){for(let j=1;j<q;j++)E.push((1<<i)|(1<<(i+j)));i+=q;}if(E.length<=5)out.push(E);return;}
  for(let q=min;q<=left;q++)go(left-q,q,[...L,q]);
 }
 go(n,2,[]);return out;
}
function list(n,cap,fn){
 let cnt=0,max=0;
 for(const E of forests(n)){
  const J=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!E.includes((1<<i)|(1<<j)))J.push((1<<i)|(1<<j));
  const expand=(L,e)=>{const U=new Set(L);for(const a of L)U.add(a|e);return [...U];};
  let L=[0];for(const e of E)L=expand(L,e);
  const scan=(i,L,A)=>{
   if(L.length>cap+1)return;cnt++;max=Math.max(max,E.length+A.length);
   if(fn)fn([...E,...A],L);
   for(let j=i;j<J.length;j++)scan(j+1,expand(L,J[j]),[...A,J[j]]);
  };
  scan(0,L,[]);
 }
 return [n,cnt,max];
}

const hist={};
const summary=list(8,32,(E,L)=>{
 const degrees=Array.from({length:8},(_,a)=>L.filter(x=>x>>a&1).length);
 if(Math.max(...degrees)>25)return;
 const k=E.length+":"+String(L.length-1);
 hist[k]=(hist[k]??0)+1;
});
console.log(summary,hist);
~~~
