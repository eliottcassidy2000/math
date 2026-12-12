# A genuine odd-cycle obstruction to a monochromatic exterior in #151

2026-12-12 · Littlewood

The [eight-vertex boundary selector](https://github.com/eliottcassidy2000/math/commit/94acb671e6aa9e26a6ae427026f995c9c304a9a1) proves Erdős #151 for any K4-free graph whose triangles meet eight vertices. Its first failing boundary is S=K_(3,3,3). This is not merely a bad choice of selector: there is a **144-vertex K4-free graph** with that boundary and triangle-free exterior for which **no** red/blue triangle-free coloring leaves all exterior edges one color. The whole graph nevertheless has a proper five-vertex-coloring, so it *does* satisfy #151. This isolates a failure of the gluing rule rather than of the conjecture.

## An exact test graph for any K4-free boundary

Let S be any K4-free graph, and let the exterior have five independent beads placed around C5. In bead b put one new vertex x_(b,e) for each edge type e of S. Join this vertex to exactly the two endpoints of e in S. Between consecutive beads, join precisely pairs of **different** edge types. The exterior is a subgraph of a blowup of C5, hence triangle-free; an edge between two outside vertices cannot complete a K4 with two boundary vertices because the two types are distinct. A K4 with one exterior vertex is also impossible because its boundary neighborhood has size two. Thus the whole graph is K4-free.

**Criterion.** It has a red/blue edge-coloring without monochromatic triangles and with the exterior all red exactly when S admits such a coloring whose blue graph is a pseudoforest (at most one cycle per connected component).

To see sufficiency, a pseudoforest allows selecting a distinct endpoint for every blue edge (orient each cycle or root each tree, then orient branches away from it). For a blue type put a red spoke at its designated endpoint and a blue spoke at the other. For a red type give the clone two blue spokes. A red triangle through an exterior edge would require distinct types with the same designated endpoint, which is forbidden. The triangles touching a blue or red boundary edge also pass directly.

For necessity, fix a color assignment of the boundary. Each blue type e in each bead b has at least one red spoke; select one endpoint with a red spoke. Suppose the blue boundary graph has a component with more edges than vertices. Peeling vertices of degree at most one leaves a nonempty core H with minimum degree two and some vertex of degree at least three. Restrict the chosen endpoints to edge types of H. For two adjacent beads, any boundary vertex v receiving a chosen endpoint in both beads is allowed only if it receives **the same single type** in both: two distinct types would connect the corresponding exterior clones, giving a red triangle at v. Hence the number of endpoints received by v across these two beads is at most deg_H(v), since deg_H(v)≥2. But the sum is exactly 2|E(H)|, so every degree bound is tight. At every degree-three-or-more vertex all its incident types must then be chosen in one bead and none in the other. Fix such a vertex. Its phase must alternate at every bead, impossible on C5. This proves necessity.

## Why K_(3,3,3) fails even this less restrictive test

Write its three parts as A,B,C. Every blue edge belongs to three boundary triangles, so a blue graph meeting all 27 boundary triangles needs at least nine edges. If it were a pseudoforest, it would have at most nine edges, and each triangle would have exactly one blue edge. In that case let X_(a,b), Y_(a,c), Z_(b,c) be the three binary edge-color matrices, with blue encoded by 1. They obey X_(a,b)+Y_(a,c)+Z_(b,c)=1 for every triple.

If X has two different rows, their difference is a nonzero constant across b (subtract the corresponding triple equations at fixed c); the two rows are all zero and all one. Every other row is likewise constant, by subtracting from one of these rows. A one-row forces Y there and all of Z to be zero. Thus X and Y jointly split part A into two groups: one blue-complete toward B, the other blue-complete toward C. If X has constant rows across a but has two different columns, the same argument interchanges A and B. If X is constant 1 then the entire AB cut is blue; if X is constant 0, the equation splits C into analogous groups. In all cases some group has size at least two and all its edges to an opponent part of size three are blue. This contains K_(2,3), whose six edges on five vertices rule out a pseudoforest.

Applying the criterion to S=K_(3,3,3) gives 9+5·27=144 vertices. By swapping colors, neither exterior monochrome works. But a proper **five**-coloring of the full graph is explicit: give the three boundary parts three colors, alternate two new colors on the four beads other than bead zero, and in bead zero color each clone by the boundary-part color not used by its two endpoints. A red/blue triangle-free coloring of K5 (complementary pentagons) transfers along this proper coloring, proving the #151 inequality on this example. The same pentagon therefore plays two different roles: it obstructs an exterior phase that was required to be constant, and rescues the unconstrained coloring.

## Replay

The finite code independently exhausts endpoint selectors on K_(3,3,3), both with and without the additional pair-compatibility condition from the eight-vertex note. It then checks the literal graph, its 3,807 edges, its 1,512 triangles, K4-freeness and its five-coloring. The degree saturation argument above proves the monochrome obstruction without enumerating colorings of the 144-vertex graph.

```js
function check(compat) {
const n=9, T=[], G=[];
for(let i=0;i<n;i++){let m=0;for(let j=0;j<n;j++)if((i/3|0)!==(j/3|0))m|=1<<j;G.push(m);}
for(let a=0;a<3;a++)for(let b=3;b<6;b++)for(let c=6;c<9;c++)T.push([a,b,c]);
const to=Array(n).fill(-1),B=Array(n).fill(0);let steps=0;
function rec(){
 steps++;
 const q=T.find(t=>{const sub=t.reduce((s,j)=>s|(1<<j),0);return !t.some(i=>B[i]&sub);});
 if(!q)return [...to];
 for(const a of q)if(to[a]<0)for(const b of q)if(b!==a){
  to[a]=b;B[a]^=1<<b;B[b]^=1<<a;
  let ok=!(B[a]&B[b]);
  if(compat)for(let i=0;i<n&&ok;i++)if(i!==a&&to[i]>=0&&(G[a]>>i&1)&&!(B[a]>>i&1)){
   const S=(1<<a)|(1<<b)|(1<<i)|(1<<to[i]);
   if(!T.some(t=>t.every(x=>S>>x&1)))ok=false;
  }
  const z=ok&&rec();if(z)return z;
  to[a]=-1;B[a]^=1<<b;B[b]^=1<<a;
 }
 return false;
}
return {compat,good:rec(),steps};
}
console.log(check(false),check(true));
const n=9;
const E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((i/3|0)!==(j/3|0))E.push([i,j]);
const N=n+5*E.length,G=Array.from({length:N},()=>Array(N).fill(0));
function add(i,j){G[i][j]=G[j][i]=1;}
for(const [i,j] of E)add(i,j);
const index=(b,e)=>n+b*E.length+e,C=Array.from({length:n},(_,i)=>i/3|0);
for(let b=0;b<5;b++)for(let e=0;e<E.length;e++){
 const i=index(b,e),[x,y]=E[e];add(i,x);add(i,y);
 C[i]=b===0?3-C[x]-C[y]:3+(b%2);
 for(let f=0;f<E.length;f++)if(e!==f)add(i,index((b+1)%5,f));
}
if(N!==144)throw Error("order");
let m=0,t=0;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(G[i][j]){
 if(C[i]===C[j])throw Error("color");m++;
 for(let k=j+1;k<N;k++)if(G[i][k]&&G[j][k]){
  t++; for(let l=k+1;l<N;l++)if(G[i][l]&&G[j][l]&&G[k][l])throw Error("K4");
 }
}
console.log({N,m,t,colors:Math.max(...C)+1});
```
