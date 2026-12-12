# Erdős #151: the exact theta fork test and obstructions invisible to every proper subset of routes

This extends the [fixed 3+3 palette theorem](./euler_erdos151_six_colour_tetrahedral_palette_two_sat_20261212.md) and the [two-cycle flower obstruction](./euler_erdos151_21_site_flower_two_cycle_23_triangle_obstruction_20261212.md). These are fixed-palette edge-selector results, not counterexamples to the numerical Erdős #151 conjecture.

## The exact two-fork test for a theta

Prune attached trees from the cross graph. A surviving theta consists of two forks and three internally disjoint routes. Each route projects to a binary relation with at least three of four pairs, because every local two-port relation has that property and composition preserves it. Each fork projects to a majority-closed relation: its constraints are 2-CNF, and taking the coordinatewise majority of three extensions preserves each clause. Every one-port projection is surjective and every two-port projection has at least three states.

If all three routes are non-full, relabel separately at each fork so that each route forbids 11. Seeking compatible fork states is then seeking two supports with empty intersection. If either fork admits the empty support, that works; if it admits a singleton, the opposite fork can set that bit to zero by surjectivity. Therefore failure requires both forks to have only supports of size at least two. The two-port projection condition forces each of the three two-element supports (00 is already impossible on those two ports, so 01 and 10 must each be realized); majority closure adds 111. Conversely these two majority families necessarily intersect. If one route is full, artificially make all full routes forbid a pair, then flip the artificial forbidden value at one fork on one full route. Failure before tightening would require majority at that fork in both normalizations, impossible because exactly one bit flipped.

An undecorated theta always works: with three actual neighbors and no attached contact, at most two direct clauses occur in a fork link (triangle-free). Two clauses on distinct pairs each eliminate two antipodal classes of cube words, and they share at least one such class (choose a simultaneous violating word if their shared bad values agree; otherwise complement one violating word). Thus at least one antipodal class has both words allowed. A flipped majority cannot admit an antipodal pair. Attached trees can be filled after assigning the boundary bits, by single-port surjectivity.

## Odd cycle across the two forks, not a small local majority

Use k>=3 parallel routes. Choose two left hubs and place k unmarked C ports on the right of each. At each hub impose the collision graph C_k across its k ports: OFF ports must form an independent set of C_k, so selected ports must form a vertex cover. Choose matching identifications between each fork's port i and let route i forbid both ports being ON. Compatible states exist precisely if C_k is bipartite: disjoint covers of the same graph must put opposite endpoints of every edge into opposite covers, and a bipartition conversely works.

For k odd the whole palette fails, yet making *any one* route full repairs it: remove that port from the cycle, choose a bipartition of the path, and put the removed port ON at both ends. Hence no proper subset of the projected route constraints detects failure, even keeping the whole local signature at both forks. The triangle is the k=3 majority. The pentagon is the first obstruction of this family missed by **every** three-route projection.

### Concrete small and bounded-codegree realizations

At each hub, cover C_k by its stars centered at even labels 0,2,...,k-1 for odd k, assigning each cycle edge exactly once. At 0 assign only the edge to 1 (the closing edge belongs to the star at k-1). Each such star with center j and assigned other ports S uses two private contact vertices a,b in marked right colors A,B. Add internal edges ab, a–port(j), and b–port(s) for s in S; both new vertices have a cross spoke to their own hub. This produces exactly the required star of conflicts by the [three-step rule](./euler_erdos151_exact_link_three_step_collision_graph_20261212.md). A port participates in at most two of the recipes; no triangle is created inside one side.

*Short board:* Put the hubs in marked left colors A,B and keep their internal edge. Use k common C ports, so each two-step route forbids 11 by the hub edge. The counts are 3k+4 vertices, 8k+5 edges, and 5k+2 triangles. At k=3 this is the 13-vertex, 17-triangle majority obstruction. At k=5 it takes 19 vertices, at k=7 it takes 25. The only edge with potential codegree above three is the hub edge, which has codegree k. A K4 would need both hubs and adjacent common neighbors, but the common neighbors are independent. To repair the board switch the right palette from A–B to A–C and select precisely the b-spokes. The hub edge hits the k common-port triangles; the other triangles satisfy the corresponding star clauses.

*Thin board with no edge codegree above three:* Put both hubs in left color A and use internally disjoint eight-step paths from U to V. Each path has color word `A C B A A C B C A`, including its two hubs. For each path's vertices 0,...,8 keep as available internal host edges 02,13,24,35,46,68. At 6 place the private right-side link path 5–a–b–7, with a,b in A,B and both cross-adjacent to 6. The seven successive projected clauses of this route forbid `11,00,11,00,11,00,11`, so it again forbids exactly 11 at the forks. It has nine private vertices (seven path interiors, two private spokes). The two hub links use the separate local C_k recipes above. On L the internal graph is the union of distance-two paths U–2–4–6–V, and on R it is triangle-free: deleting its distinct right-side ports leaves route interiors and private marked pairs; a port meets at most one end of any marked pair, and different marked pairs have no edges between them. No K4 is possible within a side or as 3+1; 2+2 would need a cross four-cycle, absent since all the paths have length eight and auxiliary cross contacts are leaves. A fork-port cross edge lies in at most two hub-link triangles and one route triangle; each other cross edge or internal edge lies in at most three by the path/star lists. Counts: 11k+4 vertices, 25k+4 edges and 13k+2 triangles.

One right palette switch from A–B to B–C repairs the thin board. Along each route select just 1–2, 3–4, 5–6 and 6–a, in addition to the internal edges selected by the palettes. At the forks select all their private a-spokes and no other cross spokes incident to them. Every triangle has one or two selected edges: in the hub stars AB and A–C are now unkept but see an a-spoke, whereas B–C is kept and sees both cross spokes off. Along the path the displayed word meets the mixed constraints directly. Both realizations occupy only two left colors and are 5-colorable, so do satisfy the numerical #151 inequality independently.

Generator (sides 0 and 1, X cross contacts, I internal; the edge lists define the entire host):
```js

function make(k,long){
 const V=[['U',0,'A'],['V',0,long?'A':'B']],X=[],I=[],PL=[],PR=[];
 const add=(v,s,c)=>{V.push([v,s,c]);return v;};
 if(!long)I.push(['U','V']);
 for(let i=0;i<k;i++){
 if(!long){const p=add('p'+i,1,'C');PL.push(p);PR.push(p);X.push(['U',p],[p,'V']);continue;}
 const q=['U',...['C','B','A','A','C','B','C'].map((c,j)=>add(i+'-'+(j+1),(j+1)%2,c)),'V'];
 PL.push(q[1]);PR.push(q[7]);for(let j=0;j<8;j++)X.push([q[j],q[j+1]]);
 for(const [j,z] of [[0,2],[1,3],[2,4],[3,5],[4,6],[6,8]])I.push([q[j],q[z]]);
 const a=add(i+'-a',1,'A'),b=add(i+'-b',1,'B');X.push([q[6],a],[q[6],b]);I.push([q[5],a],[a,b],[b,q[7]]);
 }
 for(const [hub,ports] of [['U',PL],['V',PR]])for(let j=0;j<k;j+=2){
 const a=add(hub+'a'+j,1,'A'),b=add(hub+'b'+j,1,'B');X.push([hub,a],[hub,b]);I.push([a,b],[ports[j],a],[b,ports[(j+1)%k]]);
 if(j>0)I.push([b,ports[j-1]]);
 }
 return {V,X,I};
}

```
