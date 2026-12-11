# Four triangle flags are tractable: shared stars assemble as paths and cycles

This closes the gap between [Shannon's matching algorithm at three flags](https://github.com/eliottcassidy2000/math/commit/8d2d0f1a503750c3c327c41c3f312c56ca5ef007) and the [triangle-only APX-hardness at five flags](https://github.com/eliottcassidy2000/math/commit/74c6b418d9a66cecf8c1a7551852828e4e2d7e82). The exact dichotomy is four versus five flags when proper blocks have at most three vertices.

**Theorem.** With at most four flags and proper blocks of size at most three, minimum-cost common carrier is polynomial-time solvable, including arbitrary nonnegative edge prices and forbidden edges. The algorithm uses finite local tables on paths and cycles, followed by one weighted matching. It returns an actual carrier.

## Preprocess the geometric constraints

Follow the three-flag argument. Deduplicate proper blocks, test whether their induced physical host is connected, force the only edge of a pair and both edges of a triangle with only two allowed edges. Every remaining full triangle permits at most one optional-side omission. Let the internal host consist of the union of edges available inside the proper blocks. Any successful carrier connects each component of this union regardless of the internal choices. After the internal optimization contract these components and add a minimum-cost spanning tree of external host edges. If this contracted graph is disconnected the original instance is infeasible. The internal problem is precisely maximizing the sum of costs saved by omissions, subject to every distinct full triangle using at most one omission.

## Stars of heavily shared optional edges

Call an optional edge heavy when it belongs to at least three distinct full triangle constraints. These triangles are its star, with the other optional sides called arms. No triangle belongs to two stars: two different sides of the same triangle share a vertex and can be together in only that triangle, so two heavy sides in the triangle would require at least five distinct triangle blocks through the shared vertex. Four flags allow at most four.

For a star centered at uv, every noncentral side of one of its triangles contains exactly one of u,v. At either endpoint at least three of the four flag slots are already occupied by the star. Hence **all arms at that endpoint can reach at most one triangle outside the star**, even if two arms reach the same outside triangle. Every arm can appear in at most two triangles total, one central and at most one external.

Join two stars if they share an optional arm; edges of this auxiliary graph are simple, but record every shared arm on the seam. Each of a star's at most two distinct external triangles either belongs to another star or is an ordinary (unstarred) triangle. Consequently the star interaction graph has maximum degree two, and a whole path or cycle component contacts at most two distinct ordinary triangles. To see the bound, at each star subtract its distinct neighboring stars from the budget of two external triangles. The leftover sum along a path is two, along a cycle zero, and an isolated star has at most two. A neighbor reached by two external triangles only reduces the leftover budget. This is the extra step needed beyond the isolated-heavy-edge argument for three flags.

## Local tables and the final matching

In one component compute the best saving \(f(S)\) for each set S of ordinary boundary triangles used by its omitted edges, where \(|S|\le2\). Each star has at most nine optional variables (the center and eight arms), so it has a constant-size table: enumerate internally feasible subsets, record on each neighboring seam which shared arms are omitted, record the boundary triangles consumed, and charge each shared arm's saving at just one of its endpoints. Along a path do dynamic programming with exact agreement on the seam subset and disjointness of the accumulated boundary marks. For a cycle condition on the first seam subset and enforce agreement at the closing seam. The boundary flags are two Boolean marks, even when the same ordinary triangle meets both ends of the path. This is polynomial (indeed linear in the number of stars after building the incidence lists). Backtracking recovers the omitted edges of each table entry.

Use \(f(\varnothing)\) as a baseline. For the positive gain \(f(S)-f(\varnothing)\), encode each singleton choice by an edge from its boundary triangle to one private vertex belonging to the component; encode a double choice by an edge between the two ordinary triangles. The two singleton choices share that private vertex, and a double choice meets both singleton choices. Hence matching can make at most one nonempty choice for this component, exactly as required. Infeasible or negative-gain choices are unnecessary. Nonstar optional sides meet at most two ordinary triangles; put these directly into the matching (with a fresh private vertex for a singleton). All used ordinary triangles now have capacity one, precisely the compatibility requirement. Add the baselines to the maximum matching saving, take the complement internally, then use the contracted spanning tree. This proves optimality.

The same proof works more generally whenever every heavy-star component has a bounded-width seam DP and at most two ordinary boundary triangles. The weighted matching step is standard; see [Edmonds's matching polytope](https://doi.org/10.6028/jres.069b.013).

## Exact finite replay

The replay checks the component/interface and matching reductions against uncompressed weighted omission enumeration on 2,200 flag boards, including 355 components with multiple interacting stars. Local component tables and the final matching are evaluated by tiny subset enumeration only in the replay; the general solver uses the finite-state path/cycle DP and weighted matching proved above.

~~~js
let rng=41042,rand=n=>((rng=(Math.imul(rng,1664525)+1013904223)>>>0)>>>7)%n;
const key=(a,b)=>a<b?a+','+b:b+','+a;
function packing(edges){let P=new Map([[0,0]]);for(let {mask,w} of edges)for(let [r,c] of [...P])if(!(r&mask))P.set(r|mask,Math.max(P.get(r|mask)??-Infinity,c+w));return P;}
function encode(C){const rows=[...new Map(C.flat().map(t=>[t.slice().sort().join(),t])).values()], by=new Map();
 for(let [j,t] of rows.entries())for(let a=0;a<3;a++)for(let b=a+1;b<3;b++){
   const k=key(t[a],t[b]);let e=by.get(k);if(!e){e={idx:[],w:1+rand(40)};by.set(k,e);}e.idx.push(j);
 }
 return [rows,[...by.values()].filter(()=>rand(6)).map(e=>({...e,mask:e.idx.reduce((z,j)=>z|(1<<j),0)}))];
}
function check(C){
 const [T,E]=encode(C),owner=Array(T.length).fill(-1),H=E.filter(e=>e.idx.length>=3);
 for(let [i,e] of H.entries())for(let j of e.idx){if(owner[j]>=0)throw Error('two centers');owner[j]=i;}
 const A=H.map(()=>new Set);
 for(let e of E){let r=[...new Set(e.idx.map(j=>owner[j]).filter(i=>i>=0))];if(r.length===2){A[r[0]].add(r[1]);A[r[1]].add(r[0]);}}
 if(A.some(x=>x.size>2))throw Error('degree');
 let E2=E.filter(e=>e.idx.every(j=>owner[j]<0)),seen=new Set,base=0,dummies=T.length,bundles=0,join=0;
 for(let i=0;i<H.length;i++)if(!seen.has(i)){
   const Q=new Set([i]);for(let x of Q)for(let y of A[x])Q.add(y);
   for(let x of Q)seen.add(x);if(Q.size>1)join++;
   const es=E.filter(e=>e.idx.some(j=>Q.has(owner[j]))),B=[...new Set(es.flatMap(e=>e.idx).filter(j=>owner[j]<0))];
   if(B.length>2)throw Error('boundary');bundles+=B.length;
   const bm=B.reduce((z,j)=>z|(1<<j),0),values=new Map();
   for(let [mask,w] of packing(es))values.set(mask&bm,Math.max(w,values.get(mask&bm)??-Infinity));
   const z=values.get(0);base+=z;
   for(let [mask,w] of values)if(mask&&w>z)E2.push({mask:(mask===bm&&B.length===2)?mask:mask|(1<<dummies),w:w-z});
   dummies++;
 }
 const optimal=P=>Math.max(...P.values());
 if(optimal(packing(E))!==base+optimal(packing(E2)))throw Error('matching compression');
 return [H.length,bundles,join];
}
const example=[[[0,1,2],[5,6,9]],[[0,1,3],[2,5,6]],[[0,1,4],[2,5,7]],[[0,2,5],[1,3,8]]];
let count=0,shared=0,ports=0,joined=0;
for(let i=0;i<2200;i++){
 let C;
 if(i%4===0)C=example;
 else{
   C=[];for(let j=0;j<4;j++){let A=Array.from({length:5+rand(6)},(_,i)=>i),F=[];
    while(A.length>=3)F.push(Array.from({length:3},()=>A.splice(rand(A.length),1)[0]));
    C.push(F);
   }
 }
 const [a,b,c]=check(C);count++;shared+=a;ports+=b;joined+=c;
}
console.log({count,shared,ports,joined});
~~~
