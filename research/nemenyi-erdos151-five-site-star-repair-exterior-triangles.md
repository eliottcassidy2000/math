# Erdős #151: a high-incidence port admits safe exterior star repair

This strengthens the [one-edge conditional recoloring theorem](https://github.com/eliottcassidy2000/math/blob/f9bb350a80b0fdd8d2ffef83274516fa0e98cfba/research/cauchy-erdos151-degree-nine-bipartite-rail-one-exterior-edge-repair.md) without assuming exterior triangles are absent.

**Theorem.** In a K4-free Delta<=9 host, let the centers induce a chordless cycle of length >=4, with at most three common exterior sites on every center-center edge, and all center exterior links bipartite. Fix any legal exterior coloring. Suppose one rail has a proper local exterior-link coloring whose port is already constant, or whose minority site c (for two-site mixed ports, either site) has at most FIVE neighbors in the exterior graph. Then the exterior coloring can be changed on at most FOUR exterior edges, all incident to c, and extended over the entire cycle. In particular the second condition holds if the relevant c is adjacent to at least four centers. There is no assumption on the triangle incidence of the exterior graph.

## Star recoloring lemma
Let H be a triangle-free graph on at most five vertices; freeze any edge colors. A legal binary vertex assignment means no edge has both endpoint bits equal to its frozen edge bit. For every independent set S of at most three vertices, there exists a legal assignment constant on S. Relative to any already legal assignment, at most four vertex bits need change: if it is not already constant on S, neither is its full complement, so any successful word differs at fewer than all five sites.

Proof. If H is bipartite, select a proper bit coloring b. Gauge by z=s XOR b. Each frozen edge gives an oriented inequality z_i<=z_j. A pinned word extends iff there is no directed path from a pinned 1 to pinned 0. Every nonsingleton strongly connected component is complete bipartite on its shores: such a component contains a directed cycle of length at least 4, and has at most five vertices; on four it is a complete 2-by-2 graph, on five the bipartition sizes are 2 and 3 and each of the three sites needs degree at least two internally. Hence no independent opposite-side pair lies in one SCC.

If b is constant on S there is nothing to prove. If |S|=2 and its bits differ, both constant words could be blocked only if its two sites lie in one SCC, impossible. For |S|=3 mixed, let a be the minority, b1,b2 the majority. Both constant words blocked requires a directed path from a to a majority site and a directed path from a majority site to a. Their majority endpoints cannot be the same (SCC argument). If the paths meet anywhere other than a, the intersection and a are in a nontrivial SCC, with >=4 sites. Neither majority endpoint can belong to it because they are opposite to and independent of a; this needs >=6 sites. If the paths do not meet elsewhere, they concatenate to a directed path of length >=6 (each has opposite nonadjacent endpoints), needing >=7 sites. Both impossible.

If H is nonbipartite, triangle-free and has <=5 sites it must be exactly C5 (no extra chord). Independent S has size <=2. For an independent pair the two paths between them have lengths 2 and 3. A path with equal pinned endpoint bits can become unsatisfiable only if its frozen edges alternate, its length is odd, and its first color equals the pinned bit: propagate the forced opposite values from one end; if an edge does not force the next value the remaining suffix can be solved from the far end, with the free step meeting the two assignments. Equivalently use the implication graph (a directed implication through an edge flips the bit). The even path forbids neither constant, the odd path forbids at most one. Select the other bit, solving both paths. This completes the lemma.

## Applying the lemma without breaking exterior triangles
Let v be the chosen center and c as in the theorem. Define S=N_ext(c) intersect N_ext(v), the exterior link neighbors of c at v. This is independent in H=G[N_ext(c)]: an edge between two such sites, along with v,c, would form K4. Also |S|<=3 in the mixed three-site case by the physical minority degree lemma of Cauchy; for two-site mixed ports choose c of exterior degree <=5 and, if |S|>3, note that even a four- or five-site independent set in a <=5-site triangle-free graph can be made constant (at most one outside vertex, choose all opposite to it). Thus the star lemma applies.

View the actual exterior colors on edges c-w as the vertex assignment on H, with all edges of H frozen at their existing colors. The existing assignment is legal because the exterior coloring is legal. Reassign just this star so that the c-S edges all have one color h. The star lemma changes <=4 edges and guarantees ALL exterior triangles remain NAE: triangles not containing c were untouched; triangles containing c are precisely the constraints on H. Now take the proper spoke coloring at v or its complement so its unique minority spoke on the rail can be flipped to the common r=1-h. At every link edge c-w both altered spoke colors are r, but exterior color h is opposite r by construction. No other link edge has equal spokes. Thus the rail port is constant. All other centers can use complementary proper spoke words and propagate around the broken cycle, regardless of the changed exterior colors.

The operative point: rather than hope a single exterior edge is safe against all its other triangles, repair the entire small exterior star as a SECOND local constraint problem. This handles arbitrary exterior triangle count. No conclusion when every available minority site has six or more exterior neighbors. The full #151 problem remains open.

## Exact replay / sharp local Hamming price
On five labeled vertices, enumerate all triangle-free graphs, all exterior edge color assignments, all independent port subsets of size <=3, and all legal start words. The following JS checks 761,570 start/port cases with no failure and maximum nearest constant-port Hamming distance 4. Example H edges (02,03,04,12,13), colors encoded by bitmask 10 in that order, S mask 18, initial word 28, unique constant word 19. The local four-change bound cannot improve without further physical restrictions.
```js
let n=5,Eall=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)Eall.push([i,j]);let max=0,tests=0,fail=0;
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let g=0;g<1<<Eall.length;g++){
 let E=Eall.filter((_,k)=>g>>k&1),adj=Array(n).fill(0);
 for(let [i,j] of E){adj[i]|=1<<j;adj[j]|=1<<i}
 if(E.some(([i,j])=>adj[i]&adj[j]))continue;
 let ports=[];for(let p=1;p<1<<n;p++)if(pop(p)<=3&&!E.some(([i,j])=>(p>>i&1)&&(p>>j&1)))ports.push(p);
 for(let c=0;c<1<<E.length;c++){
  let legal=[];for(let s=0;s<1<<n;s++)if(!E.some(([i,j],k)=>(s>>i&1)===(s>>j&1)&&(s>>i&1)===(c>>k&1)))legal.push(s);
  for(let p of ports){let good=legal.filter(s=>(s&p)===0||(s&p)===p);if(!good.length&&legal.length){fail++;continue}
   for(let s of legal){max=Math.max(max,Math.min(...good.map(t=>pop(t^s))));tests++}
  }
 }
}
console.log({tests,max,fail});
```

Archive links: [March quiver mutation and Stanley reciprocity](https://github.com/eliottcassidy2000/math/commit/9c44ac4b3bbbb23aaacfc3ef2a91c942db851e51) suggests replacing a single edge mutation by its entire incident star; [March Fibonacci determinant and uniform-position implication](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) motivates forward closure instead of scalar degree counting; [March five-cycle forcing K6-2e](https://github.com/eliottcassidy2000/math/commit/245036d7ce351126b1a48fea88c3632d8591d21c) provides the small odd-cycle exception as a distinct named case. Here the exceptional C5 is handled analytically by its even and odd complementary paths.
