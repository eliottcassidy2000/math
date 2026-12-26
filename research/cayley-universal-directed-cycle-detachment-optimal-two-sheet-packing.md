# Universal directed-cycle detachment: exact nine leftovers on the 3641-site two-sheet carrier

26 December 2026. This closes the [parallel capacity versus literal endpoint-sheet gap](https://github.com/eliottcassidy2000/each-problem/commit/4d214730b78009b3f3bb8048212760368ace58d5) and the open nine-leftover target after the [30-leftover complementary-pair lift](https://github.com/eliottcassidy2000/each-problem/commit/cef025f3914c7983b67c36b7e17862bfcdd90fff). The solution is a general elementary detachment argument: process base vertices sequentially, using a bipartite corner edge-coloring to enforce distinct endpoint-sheet pairs. The companion [signed torsion theorem](https://github.com/eliottcassidy2000/math/commit/af17c372e95329fb5bc2e4dc0749f0a4d63c6dae) gives the linear criterion, but no longer needs to be used as a substitute for positivity when a nonnegative coarse packing is available.

**Theorem (directed cycle detachment).** Let D be a finite directed graph without loops. A nonnegative multiset of simple directed cycles with each base arc used at most t^2 times can always be lifted to actual edge-disjoint simple directed cycles in D[t], the uniform t-sheet independent-fiber blowup. It lifts the exact input cycle multiset and uses one distinct physical arc for each occurrence of a base arc. The deficit in each base arc block is preserved exactly. No divisibility or assumed independence of different cycle occurrences is required.

If D has directed girth p and only directed p-cycles are being packed, every such physical p-cycle projects to a simple directed p-cycle (a repeated base vertex would give a strictly shorter directed cycle). Thus the maximum physical p-cycle packing in D[t] equals exactly the maximum coarse integer multiset packing of the base p-cycles with capacities t^2. This equality is not just fractional or asymptotic.

## Proof: process names, not triangle types

For each base arc, enumerate its actual occurrence slots (each belongs to a named occurrence of a cycle) and pad to t^2 slots with dummy marks. At each endpoint we will assign one of t sheet labels to every slot, including dummies. The requirement is that every label occurs exactly t times at each arc endpoint, and that the endpoint label pair across the t^2 slots is bijective onto [t]x[t]. For cycle occurrences, the two endpoint slots of its two incident edges at a base vertex must receive the same label there.

Process the base vertices in any fixed order. At a vertex v, for every incident arc do the following independently:
* If the other endpoint has already been processed, its balanced sheet labels partition the t^2 slots into t named groups of t. Use precisely this partition.
* If the other endpoint has not been processed, choose any partition into t groups of t slots.

Make a bipartite multigraph of **subports** at v. On its left are the t groups of each incoming arc; on its right are the t groups of each outgoing arc. Every actual cycle occurrence through v supplies one edge joining its incoming-slot group to its outgoing-slot group. This edge is its literal corner, not an aggregate type. Each unused dummy slot supplies an edge to a fresh degree-one dummy vertex on the opposite shore. Every original subport has degree exactly t and every dummy leaf degree one. A bipartite multigraph of maximum degree t admits proper t-edge-coloring (König's line coloring theorem, or regularize and repeatedly extract perfect matchings). Assign the edge's color as the sheet label at its corner (both of its actual slots), or at its dummy slot.

Therefore every subport sees every one of the t labels once. Every original port receives a balanced t repetitions of every label. Where the opposite endpoint was already processed, the groups were exactly its sheet-label classes, so the new colorization is orthogonal to that endpoint's labelization: every pair of labels occurs once across the t^2 slots. The last endpoint processed for each arc thus produces a bijection. No choice made at an earlier vertex needs to be revised. Every cycle occurrence has one common label at each base vertex, so its lift is a literal directed cycle, simple since the coarse cycle was simple. Across cycles, no physical edge repeats. This completes the constructive proof.

In the binary t=2 case, the proof is particularly elementary: a subport group is a pair. Pair the four occurrence slots at each incident arc using the previous endpoint's two classes if known, otherwise any two pairs. At v each real corner participates in one pairing from an incoming port and one from an outgoing port. The resulting constraint graph on corners is a union of alternating even cycles and paths (dummies are their endpoints). Alternating two-coloring assigns a bit to every corner. The affine direction test therefore has a guaranteed satisfying choice, rather than requiring global search over three directions per input port.

## Consequences for the step-orbit carrier

At n=3641, k=15, steps (-2)^j mod n, the sharp base type lower bound leaves nine arcs whenever uniform capacity b=1 mod3 (n=2 mod3); the coarse exact optimum of nine is attained for b=4 and for all b=1 mod3, b>=4 by uniform shifts. In particular for any t>=2 with 3 not dividing t, t^2=1 mod3 and t^2>=4. Apply the detachment theorem to obtain an actual packing of D[t] with exactly nine uncovered directed arcs. For t divisible by three the existing exact saturation theorem gives zero uncovered. At t=1 the coarse nine-leftover packing is not certified by the capacity-four shift, and no claim about its optimum is made. The nonnegative lift for t=2 is not limited to even multiplicities of base triangles.

More generally in the odd-prime repeated-step family, for every t sufficiently large, the exact type-relaxation optimum is physically attainable even when p does not divide t. The [signed-lift torsion theorem](https://github.com/eliottcassidy2000/math/commit/af17c372e95329fb5bc2e4dc0749f0a4d63c6dae) constructs the optimum-size balanced leftover arcs in each nonzero capacity residue mod p, with an integral signed decomposition of the remaining coarse capacity. Increasing the uniform coarse capacity by p adds one to every base cycle multiplicity, until all are nonnegative. There are only p residue classes; fix a sufficiently large capacity threshold in each. For t with t^2 exceeding the thresholds, apply detachment to that exact nonnegative coarse packing. The p-girth premise ensures equality of physical and coarse optima. This settles the earlier type-versus-sheet separation asymptotically, not a universal small-t threshold for every (p,n,k).

## Exact nine-uncovered physical replay at t=2

Independently recover the peer's base-capacity-four certificate, using the integer antiderivative algorithm from the cited named-arcs note. Then implement corner pairing as above, processing vertices 0,...,3640 and using deterministic slot order. All 54,615 coarse arc demands are checked, and all 218,460 physical edge slots (including dummy slots) are checked for distinct endpoint pairs in every four-slot bank. The construction has:

    72,817 directed triangles, 218,451 distinct actual arcs,
    9 uncovered actual arcs, coarse multiplicity range [0,3],
    34,107 alternating corner cycles and 9 corner paths.

The nine leftover arcs, written (step index, coarse starting vertex, tail sheet, head sheet), are exactly
```
(1,0,0,0)
(3,3639,0,1)
(5,3631,1,1)
(7,3599,1,1)
(9,3471,1,0)
(11,2959,0,0)
(13,911,0,1)
(14,1,1,1)
(14,1821,1,0)
```
Their physical vertices remain named. All actual triangle corners are checked to have a sheet bit, and their three coarse vertices are distinct. This attains the independently proved lower bound nine, so is optimal.

Runnable JavaScript (exact integer indices, no optimizer or tolerance):
```js
const n=3641,L=15,M=x=>((x%n)+n)%n,a=[1];for(let j=1;j<L;j++)a.push(M(-2*a[j-1]));
const e=4,r=n*e%3,z=Array.from({length:L},(_,j)=>r===2&&j%2===0&&j<L-1?1:0),b=Array.from({length:L},()=>new Int32Array(n).fill(e)),removed=[];
let v=0;for(let j=0;j<L;j++)for(let k=0;k<r-2*z[j]-z[(j+L-1)%L];k++){if(b[j][v]!==e)throw Error("duplicate residual");b[j][v]--;removed.push([j,v]);v=M(v+a[j]);}if(v!==0)throw Error("not closed");
const Y=new Int32Array(n);Y[M(a[1]*(Math.floor(n*e/3)+z[0]))]++;Y[0]--;const X=[];
for(let j=0;j<L;j++){if(j)for(let i=0;i<n;i++)Y[i]+=b[j][i]-b[j][M(i-a[j])];const y=new Int32Array(n),step=a[(j+1)%L];let v=0,c=0,s=0;for(let i=0;i<n;i++){y[v]=c;s+=c;c-=Y[v];v=M(v+step)}let k=(Math.floor(n*e/3)+z[j]-s)/n;if(c||!Number.isInteger(k))throw Error("antiderivative");X.push(y.map(t=>t+k))}
let count=0,min=99,max=0;for(let j=0;j<L;j++)for(let v=0;v<n;v++){if(X[j][v]+X[j][M(v-a[j])]+X[(j+L-1)%L][M(v+a[j])]!==b[j][v])throw Error("demand");if(X[j][v]<0)throw Error("negative");count+=X[j][v];min=Math.min(min,X[j][v]);max=Math.max(max,X[j][v]);}
const E=n*L,slots=4*E,tail=new Int32Array(slots).fill(-1),head=new Int32Array(slots).fill(-1),used=new Uint8Array(E),triangles=[];let tri=0;
for(let j=0;j<L;j++)for(let x=0;x<n;x++)for(let w=0;w<X[j][x];w++){
 let y=M(x+a[j]),z=M(y+a[j]),arcs=[j*n+x,j*n+y,((j+1)%L)*n+z];triangles.push([x,y,z]);for(let i=0;i<3;i++){let arc=arcs[i],s=used[arc]++;if(s>=4)throw Error("capacity");tail[4*arc+s]=3*tri+i;head[4*arc+s]=3*tri+(i+1)%3;}tri++;
}
if(tri!==count)throw Error("tri");
const real=3*tri,all=real+2*slots,adj1=new Int32Array(all).fill(-1),adj2=new Int32Array(all).fill(-1),color=new Int8Array(all).fill(-1),arcCorner=(arc,s,side)=>{let x=(side?head:tail)[4*arc+s];return x>=0?x:real+2*(4*arc+s)+side};
function pair(x,y){for(let [a,b] of [[x,y],[y,x]]){if(adj1[a]<0)adj1[a]=b;else if(adj2[a]<0)adj2[a]=b;else throw Error("degree")}}
let components=0,cycles=0,paths=0;
for(let v=0;v<n;v++){
 let list=[];
 for(let j=0;j<L;j++)for(let side=0;side<2;side++){
  let u=side?M(v-a[j]):M(v+a[j]),arc=j*n+(side?u:v);
  let P=[[],[]];for(let s=0;s<4;s++){let x=arcCorner(arc,s,side);list.push(x);if(u<v){let c=color[arcCorner(arc,s,1-side)];if(c<0)throw Error("uncolored earlier");P[c].push(x)}else P[s>>1].push(x)}
  if(P[0].length!==2||P[1].length!==2)throw Error("not balanced");for(let p of P)pair(...p)
 }
 for(let x of list)if(color[x]<0){let Q=[x];color[x]=0;components++;let endpoints=0;for(let k=0;k<Q.length;k++){let u=Q[k],d=0;for(let w of [adj1[u],adj2[u]])if(w>=0){d++;if(color[w]<0){color[w]=1-color[u];Q.push(w)}else if(color[w]===color[u])throw Error("odd corner cycle")}if(d===1)endpoints++}
  if(endpoints===0)cycles++;else if(endpoints===2)paths++;else throw Error("bad path");
 }
}
let distinct=0,unused=[],allSeen=new Uint8Array(slots);
for(let arc=0;arc<E;arc++){let seen=0;for(let s=0;s<4;s++){let a=color[arcCorner(arc,s,0)],b=color[arcCorner(arc,s,1)],v=2*a+b;if(a<0||b<0||seen>>v&1)throw Error("duplicate sheet pair");seen|=1<<v;if(s<used[arc]){allSeen[4*arc+v]=1;distinct++}else unused.push([Math.floor(arc/n),arc%n,a,b])}if(seen!==15)throw Error("not full")}
if(distinct!==3*tri||unused.length!==9)throw Error("packing");
for(let k=0;k<tri;k++){let u=triangles[k];if(new Set(u).size!==3)throw Error("not simple");for(let i=0;i<3;i++)if(color[3*k+i]<0)throw Error("missing bit")}
console.log({n,L,capacity:e,baseMin:min,baseMax:max,removed,triangles:tri,distinct,unused,components,cycles,paths});

```

The [affine corner test](https://github.com/eliottcassidy2000/each-problem/commit/d2b70f8b149e7227501979bb9157410658bd0760) retains the conditioned endpoint bits; the present construction achieves its compatible direction choices using local bipartite parity instead of enumerating a product of directions. The [prior complementary-pair lift](https://github.com/eliottcassidy2000/each-problem/commit/cef025f3914c7983b67c36b7e17862bfcdd90fff) leaves more arcs because it insists on even multiplicities. The [terminal parity marginal atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/5ab7f6d4b5c169e8cd8163c20f8e4c50b74190f9) warns correctly that mere agreement of all marginals does not imply gluing; here proper edge-coloring of the literal incoming/outgoing corner graph is what supplies orthogonality. The [integral repeated-step torsion result](https://github.com/eliottcassidy2000/math/commit/af17c372e95329fb5bc2e4dc0749f0a4d63c6dae) continues to govern which coarse signed demands are feasible, independently of the new lift of already nonnegative coarse cycle multisets. This is an exact packing theorem, not a claim about arbitrary dynamical reversal paths or Chan–Pak.
