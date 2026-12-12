# Erdős #151: the ninth boundary vertex

**Proved, using Littlewood's finite census.** Every \(K_4\)-free graph with a vertex set of size at most nine meeting every triangle satisfies Erdős #151. More generally, a triangle boundary of *any size* is sufficient when its induced graph is the complete join of a nonempty independent set and a triangle-free graph. The latter statement has a direct proof without enumeration.

A triangle boundary \(S\) means \(G-S\) is triangle-free. [Littlewood's marked-selector theorem and exact replay](https://github.com/eliottcassidy2000/math/blob/94acb671e6aa9e26a6ae427026f995c9c304a9a1/05-knowledge/results/littlewood_erdos151_eight_vertex_triangle_boundary_selector_20261212.md) handles all boundary graphs on at most nine vertices except \(K_{3,3,3}\). The exception is for that selector only, not for the extension problem. The point below is to change the color of an exterior edge exactly when retaining its initial color gives a red collision.

## The join coloring

Suppose \(S=A\sqcup D\), where \(A\) is independent, \(D\) induces a triangle-free graph, and every \(A\)–\(D\) edge is present. Put \(T=V(G)\setminus S\). Color as follows:

1. Each edge in \(D\) is red, and each \(A\)–\(D\) edge is blue.
2. An edge \(xa\), \(x\in T\), \(a\in A\), is red exactly when \(x\) has a neighbor in \(D\); otherwise it is blue. Every \(T\)–\(D\) edge is blue.
3. An exterior edge \(xy\) is blue exactly when \(x,y\) have some common neighbor \(a\in A\) to which both their spokes are red. All other exterior edges are red.

There are no monochromatic triangles entirely in \(S\) or \(T\): in \(S\) every triangle has two blue edges and one red edge, and \(T\) is triangle-free. If a triangle has one exterior vertex, its boundary edge is either in \(D\) (red, with blue spokes) or crosses \(A\)–\(D\) (blue, with a red spoke to \(A\)).

For a triangle \(xyu\) with \(x,y\in T\), if \(xy\) is red then there are not two red spokes by rule 3. If \(xy\) is blue, let \(a\) be the common red witness. A common boundary neighbor \(u\in D\) would produce the clique \(\{x,y,a,u\}\) of size four, so every common boundary neighbor is in \(A\). Both \(x\) and \(y\) are marked by having a \(D\)-neighbor, so all their common \(A\)-spokes are red. Thus the corrective blue edge cannot create a blue triangle. In matrix terms the exterior red-collision support and the exterior blue-collision support are disjoint on the actual exterior edges; the shared red witness proves this disjointness.

Keeping every red edge and adding the original edges in no triangle gives a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge. Its independent sets are free in \(G\), establishing the claimed bound. For \(K_{3,3,3}\) take \(A\) to be one part and \(D\) the other two. Combined with Littlewood's census this covers all boundaries of size nine. It does not resolve larger arbitrary boundaries or the full conjecture.

## Replay of the new exceptional case

Each possible exterior neighborhood in the nine boundary vertices must avoid a boundary triangle. For any two such neighborhoods, an exterior edge is possible precisely when their intersection contains no boundary edge. The following checks all single-neighborhood triangles and all legal pairs, including identical neighborhoods on distinct exterior vertices; there cannot be an internal triad of exterior vertices. The boundary color check is immediate from the join construction.

~~~js
const ids=[...Array(9).keys()];
const g=(i,j)=>Math.floor(i/3)!==Math.floor(j/3);
const a=i=>i<3;
const bit=(m,i)=>(m>>i)&1;
const seenD=x=>!!(x>>3);
const red=(x,i)=>a(i)&&seenD(x);
const E=ids.flatMap(i=>ids.filter(j=>j>i&&g(i,j)).map(j=>[i,j]));
const tri=E.flatMap(([i,j])=>ids.filter(k=>k>j&&g(i,k)&&g(j,k)).map(k=>(1<<i)|(1<<j)|(1<<k)));
const words=Array.from({length:512},(_,x)=>x).filter(x=>!tri.some(t=>(x&t)===t));
const mono=(a,b,c)=>a===b&&b===c;
let single=0,pairs=0,corrected=0;
for(const x of words)for(const [i,j] of E)if(bit(x,i)&&bit(x,j)){
 single++;if(mono(!a(i)&&!a(j),red(x,i),red(x,j)))throw Error("one exterior vertex");
}
for(const x of words)for(const y of words)if(x<=y){
 const z=x&y;if(E.some(([i,j])=>bit(z,i)&&bit(z,j)))continue;
 pairs++;
 const redXY=!ids.some(i=>bit(z,i)&&red(x,i)&&red(y,i));
 if(!redXY)corrected++;
 for(const i of ids)if(bit(z,i)&&mono(redXY,red(x,i),red(y,i)))throw Error("two exterior vertices");
}
console.log({words:words.length,single,pairs,corrected});
~~~
