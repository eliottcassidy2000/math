# Erdős 151: all triangle palettes of maximum vertex incidence EIGHT have a selector

**Theorem.** Every finite 3-uniform hypergraph H with at most eight allowed triples incident to each vertex admits a red/blue coloring of its unordered pairs with no monochromatic allowed triple.

This extends [Cauchy's max-seven theorem](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70), [our max-eight page-price reduction to two dense links](https://github.com/eliottcassidy2000/math/commit/953f05038da0163376bdc9c935b1c87527df5ef9), and Cauchy/Hardy/Fermat's concurrent eight-incidence census and dumbbell repairs. The proof combines page pricing with universal extension of two or three NAMED neighboring vertices, and does NOT assert a solution of unrestricted Erdős #151.

## 1. Reduction and simultaneous repair

Choose an inclusion-minimal nonselector. Every used pair then has codegree >=2, and each nonempty link must fail universal extension. The preceding exact catalog and affine endpoint-price theorem reduce it to the case with a dense vertex v: link K5 minus two edges, either adjacent missing edges (type A) or disjoint missing edges (type B). The local atlas contains ten eight-edge and four old exceptional types. Fix one degree-four neighbor u of v (there are two for A, one for B). Its whole codegree-four page list W is the four other neighbors of v. Consequently the link of u must be one of the 14 types having a degree-four vertex, and the four common neighbors can be placed in every permutation of W; other neighbors of u must lie outside the six-site set. This exhausts the possible two-anchor charts without assuming any other triangle in the ambient graph.

The exact universal extension test for a vertex set R is simple. Color all pairs touching R by a candidate binary assignment. For an allowed triple with at least two vertices in R, all three pairs are variables, and reject monochromatic assignments. For a triple with exactly one R vertex, equal colors on its two variable pairs force the one fixed outside pair to the opposite color; mixed colors force nothing. Reject conflicting forced outside colors, then mark all remaining outside completions as extendable. If every outside precoloring is marked, delete R and extend the resulting selector by this chart.

Checking all two-anchor charts (240 per choice of degree-four neighbor, 720 total) yields:

| link of v | neighbor choices | charts | not universally extendable |
|---|---:|---:|---:|
| A (adjacent missing edges) | 2 | 480 | 8 |
| B (disjoint missing edges) | 1 | 240 | 16 |
| total | 3 | 720 | 24 |

Every failed two-anchor exterior signature has exactly two forbidden precolorings. In all eight A failures the second anchor also has type A. In all sixteen B failures it has type B. Up to six-site labels with anchors 0,1, the A failures have one shape, and B failures have two. No sparse link is hostile on this seam.

## 2. Repair the A/A remainder in three vertices

The common labeled shape of A/A hostile charts is
```
012 013 014 015 023 024 025 034 123 124 125 134.
```
The third vertex 2 has codegree four both to 0 and to 1. Since a minimal nonselector cannot have one of the successfully repairable two-anchor charts, its link must also be type A (apply the two-anchor result to 0,2). Both of its high partners are 0,1, so its entire five-neighbor set is inside {0,1,3,4,5}; through vertex 2 only one additional triangle can occur, namely 234,235, or 245. Every one of these three complete triple-anchor charts is universally extendable, with 12 variable pairs and at most 2 fixed outside pairs. Exact replay checked all 24 labeled choices inherited from the eight hostile pair orientations. The shape is the same under the two choices of high neighbor of the original A vertex, with the common site 2 consistently named by the first shared degree-four page.

Hence A cannot occur.

## 3. Repair the B/B remainder in three vertices

The two remaining shapes have the v-link on W={2,3,4,5} equal to a four-cycle, and the u-link on W a different four-cycle (the missing matching differs). They can be represented by
```
012 013 014 015 024 025 034 035 123 125 134 145
012 013 014 015 024 025 034 035 123 124 135 145.
```
Pick the same marked common vertex w=2. It has codegree exactly three to both anchors. Its prescribed link edges include 01 plus two outside neighbors joined to 0 and two joined to 1. Because the two four-cycles differ, their two neighbor sets at w intersect in one and cover the other three common sites. Thus its link includes all five known neighbors, and any additional neighbor must be outside the six-site set. Moreover no new link edge incident to 0 or 1 is permitted, because both their triangle lists are already complete.

Place each atlas link with two degree-three vertices at 0,1, map remaining sites injectively onto {3,4,5} and the required number of anonymous external sites 6,7, and keep only exact agreement on the links incident to 0,1. There are five distinct labeled completions per hostile B/B pair chart, giving 80 tests over the sixteen original placements (ten distinct full B/B triple charts). All are universally extendable when R={0,1,2}. They use 12 or 13 variable pairs and at most 5 fixed outside pairs. Together with A, 104 tests of full triple-anchor charts and 13 distinct triangle lists fail zero times.

Hence B cannot occur either. Both contradict the requirement on a minimal nonselector obtained by the endpoint tariff. QED.

## 4. Complete replay code

The following JavaScript uses the exact preceding link atlas, lists the frozen constraints and tests every incident assignment. It needs no libraries. It reproduces 720 two-anchor charts, 24 hostile charts, 24 A/A triple tests and 80 B/B triple tests with zero hostile triple charts. The atlas is included explicitly so no unstated isomorphism convention or representative choices are needed. The <=8 local atlas itself was enumerated in the cited preceding note.

```javascript
const links=[{"n":5,"deg":[4,4,3,3,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3]]},{"n":5,"deg":[4,3,3,3,3],"es":[[0,1],[0,2],[0,3],[0,4],[1,3],[1,4],[2,3],[2,4]]},{"n":6,"deg":[5,3,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,4],[1,5],[2,3]]},{"n":6,"deg":[4,4,2,2,2,2],"es":[[0,1],[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3]]},{"n":6,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,5],[2,5],[3,4]]},{"n":6,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,4],[0,5],[1,3],[1,5],[2,3],[2,4]]},{"n":6,"deg":[3,3,3,3,2,2],"es":[[0,2],[0,3],[0,5],[1,2],[1,3],[1,4],[2,3],[4,5]]},{"n":6,"deg":[3,3,3,3,2,2],"es":[[0,1],[0,3],[0,5],[1,2],[1,5],[2,3],[2,4],[3,4]]},{"n":7,"deg":[4,2,2,2,2,2,2],"es":[[0,3],[0,4],[0,5],[0,6],[1,2],[1,6],[2,5],[3,4]]},{"n":7,"deg":[3,3,2,2,2,2,2],"es":[[0,2],[0,5],[0,6],[1,3],[1,4],[1,6],[2,5],[3,4]]},{"n":4,"deg":[3,3,3,3],"es":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]},{"n":5,"deg":[4,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[3,4]]},{"n":5,"deg":[4,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[2,4]]},{"n":6,"deg":[3,3,2,2,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[3,4],[3,5],[4,5]]}];
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]]}
const key=a=>a.slice().sort((a,b)=>a-b).join(",");
const unique=a=>[...new Map(a.map(e=>[key(e),e.slice().sort((a,b)=>a-b)])).values()];
function ext(tris,S){
  let fixed=new Map(),vars=new Map();
  for(let [a,b,c] of tris)for(let [i,j] of [[a,b],[a,c],[b,c]]){
    let m=S.includes(i)||S.includes(j)?vars:fixed,k=key([i,j]);
    if(!m.has(k))m.set(k,m.size);
  }
  let tt=tris.map(([a,b,c])=>[[a,b],[a,c],[b,c]].map(([i,j])=>{
    let k=key([i,j]);return S.includes(i)||S.includes(j)?[0,vars.get(k)]:[1,fixed.get(k)];
  }));
  let N=1<<fixed.size,good=new Uint8Array(N);
  for(let m=0;m<(1<<vars.size);m++){
    let f0=0,f1=0,valid=true;
    for(let tri of tt){
      let uv=tri.filter(([a])=>a===0).map(([,i])=>m>>i&1);
      if(uv.length===3){
        if(uv.every(x=>x===uv[0])){valid=false;break}
      }else if(uv[0]===uv[1]){
        let k=tri.find(([a])=>a===1)[1];
        if(uv[0])f0|=1<<k;else f1|=1<<k;
        if(f0&f1){valid=false;break}
      }
    }
    if(!valid)continue;
    let free=(N-1)^(f0|f1);
    for(let z=free;;z=(z-1)&free){good[f1|z]=1;if(z===0)break}
  }
  return good.reduce((s,g)=>s+!g,0);
}
let pairCount=0,badPair=0,Acount=0,Bcount=0,fullNames=new Set();
for(let t=0;t<2;t++){
  let V=links[t];
  for(let u=0;u<V.n;u++)if(V.deg[u]===4){
    let W=V.es.filter(e=>e.includes(u)).map(e=>e[0]===u?e[1]:e[0]);
    let mapV=new Map([[u,1],...W.map((x,i)=>[x,2+i])]);
    let tv=V.es.map(([a,b])=>[0,mapV.get(a),mapV.get(b)]);
    for(let a=0;a<links.length;a++){
      let U=links[a];
      for(let v=0;v<U.n;v++)if(U.deg[v]===4){
        let common=U.es.filter(e=>e.includes(v)).map(e=>e[0]===v?e[1]:e[0]);
        let external=Array.from({length:U.n},(_,i)=>i).filter(x=>x!==v&&!common.includes(x));
        for(let perm of perms([2,3,4,5])){
          let mapU=new Map([[v,0],...common.map((x,i)=>[x,perm[i]]),...external.map((x,i)=>[x,6+i])]);
          let pair=unique([...tv,...U.es.map(([a,b])=>[1,mapU.get(a),mapU.get(b)])]);
          pairCount++;
          let failure=ext(pair,[0,1]);if(!failure)continue;
          badPair++;if(a!==t||failure!==2)throw Error("bad pair shape");
          if(t===0){
            // Verify vertex 2 has codegree four at both anchors.
            for(let i of [0,1])if(pair.filter(e=>e.includes(i)&&e.includes(2)).length!==4)throw Error("wrong third anchor");
            for(let z of [[2,3,4],[2,3,5],[2,4,5]]){
              let tris=unique([...pair,z]);Acount++;
              fullNames.add("A:"+tris.map(key).sort().join(";"));
              if(ext(tris,[0,1,2]))throw Error("A");
            }
          }else{
            let w=2,base=pair.filter(e=>e.includes(w)).map(e=>e.filter(x=>x!==w));
            if(new Set(base.flat()).size!==5)throw Error("missing known neighbor");
            let seen=new Set();
            for(let L of links){
              if(L.n<5)continue;
              for(let i=0;i<L.n;i++)if(L.deg[i]===3)for(let j=0;j<L.n;j++)if(j!==i&&L.deg[j]===3){
                let rem=Array.from({length:L.n},(_,k)=>k).filter(k=>k!==i&&k!==j);
                let target=[3,4,5,...Array.from({length:L.n-5},(_,k)=>6+k)];
                for(let p of perms(target)){
                  let m=new Map([[i,0],[j,1],...rem.map((k,l)=>[k,p[l]])]);
                  let mapped=L.es.map(e=>e.map(k=>m.get(k)));
                  if(mapped.filter(e=>e.includes(0)||e.includes(1)).map(key).sort().join(";")!==base.map(key).sort().join(";"))continue;
                  let ck=mapped.map(key).sort().join(";");if(seen.has(ck))continue;seen.add(ck);
                  let tris=unique([...pair,...mapped.map(e=>[w,...e])]);Bcount++;
                  fullNames.add("B:"+tris.map(key).sort().join(";"));
                  if(ext(tris,[0,1,2]))throw Error("B");
                }
              }
            }
            if(seen.size!==5)throw Error("unexpected atlas completion count");
          }
        }
      }
    }
  }
}
if(pairCount!==720||badPair!==24||Acount!==24||Bcount!==80||fullNames.size!==13)throw Error("count");
console.log({pairCount,badPair,Acount,Bcount,distinctTripleCharts:fullNames.size});
```

## 5. Interpretation and archive roots

- [Cauchy incidence seven crossing-bowtie synchronization](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70): the two-anchor page list is one physical list shared by its endpoints. 
- [Endpoint-site page tariff](erdos151-degree-eight-analytic-endpoint-page-tariff.md): control all sparse links globally and leave only two small geometries for named repair.
- [Marked octahedron six-star lift](https://github.com/eliottcassidy2000/math/commit/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb): the crucial distinction is joint repair at several vertices rather than two individually valid local colors (Petersen cut/cycle seam).
- The 3-anchor compiler is analogous to the marked lattice comparison approach in the current Andrica and Pfaffian overlap seminar: preserve actual outside colors, then compare simultaneous completions, not a scalar count.

This closes the entire max-vertex-incidence-eight palette class. It does not close incidence nine or the unrestricted clique-transversal conjecture. In particular it is not a claim about arbitrary host graphs of maximum degree eight; the palette condition is different. The next problem is to extend the price-and-repair decomposition to nine allowed triangle incidences.
