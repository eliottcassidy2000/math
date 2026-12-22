# The online erasure gap stays exact after connecting the square blocks

[Euclid’s rectangular law](https://github.com/eliottcassidy2000/math/blob/737b3068d86e8ae2beb348fe31b7c5f8e10c5b37/research/euler-gilbreath-bipartite-pair-observer-rectangular-erasure-law.md) and [Euler’s disjoint-square amplification](https://github.com/eliottcassidy2000/math/blob/53a858b95c884d045e0f163bc5b8a7b2b6229b7e/research/euler-gilbreath-adaptive-erasure-penalty-square-union.md) can be combined without letting intercomponent queries erase the penalty. This is an exact result in the legal-pair observer model, with sufficient distinct private reads, not a statement that these larger Boolean families occur on consecutive primes.

For integers m≥1 and 2≤d≤2m there is a 2-vertex-connected bipartite graph of maximum degree d+1 and (2d+4)m vertices with the following exact pair savings, for every 0≤e≤m:
```
online guaranteed pairs       (d+2)m − e
preselected-deletion minimum  (d+2)m − floor(e/d).
```
Therefore the difference in total read attempts (charging the same e erased reads) is e−floor(e/d). At d=2 the graph is planar and subcubic: an even backbone cycle with each square joined to it by two links, not by an articulation. The delay penalty at e=m is ceil(m/2) on a connected 8m-site bank. Allowing higher maximum degree makes the ratio between the penalty and e approach one, which cannot be exceeded since probing a fixed maximum matching loses at most one success per erasure.

## Construction

Take a bipartite core with shores H and W of size 2m each indexed cyclically modulo 2m. Join H_i to W_(i+j) for j=0,…,d−1. The shifts are d edge-disjoint perfect matchings; shifts 0 and 1 contain a Hamilton cycle. Add m disjoint gadgets K_(d,d). Attach gadget i at two distinct ports on the *same* shore of that gadget, with one edge from H_(2i) and one from H_(2i+1). The attached ports get color opposite to H, and each hub has degree d+1.

Removing any one vertex leaves the graph connected: the affected core or gadget stays connected and no gadget loses both attachments. For d=2, in the core cycle the two hubs for each gadget bound a two-edge arc; draw each square with its two links in a separate exterior region beside its arc. The other arcs separate the regions.

The crucial invariant is that **every edge that is not internal to a gadget touches a unique hub in H**. Therefore no sequence of successful pair reads can obtain more than 2m such pairs, including all pairs on the core and on the links. This is stronger than trying to bound only the number of links used.

## Online calculation

Ignoring the links, probe a fixed perfect matching of the core and of every gadget. At most e of its (d+2)m edges are erased, proving the lower guarantee.

For the reverse, target e gadgets. In a targeted gadget, as soon as any site is settled outside a successful local pair, at most d−1 local pairs can still be obtained. If that never happens, permit its first d−1 local pair successes. There is then only one possible pair joining the two remaining sites; erase that query if it occurs. Thus each targeted gadget contributes at most d−1 internal pairs, using at most one erasure. Untargeted gadgets contribute at most d, and the hub invariant bounds all other successes by 2m. The general matching-game cost relation converts this saving bound to an attempt bound without counting unused erasures after termination.

## Preselected-deletion calculation

Ignore all links. Each component (the core and each gadget) has d edge-disjoint perfect matchings. If e_i edges were removed there, at least one matching lost at most floor(e_i/d) edges. These separate matchings give at least (d+2)m−floor(e/d) edges in total, since sums of floors cannot exceed the floor of the total and erasures on the links do not matter.

For the reverse, predelete the d internal edges at one site in each of floor(e/d) gadgets. Each affected gadget loses one possible internal pair. All the other edges still charge the same 2m-hub cap; thus no link can repair the loss in total size.

## Small exact recurrence checks at d=2

The two rows below compare the one-link outerplanar variant and the two-link 2-connected variant at m=2. Each triple is (erasure budget, online pair guarantee, static minimum). The recurrence tries all legal pair choices and adaptive erasures independently of the proof strategy. The static computation tries every deletion subset of the given size.

```js
const answer=(()=>{function test(m,r){
 let n=(2*r+4)*m,E=[],core=2*r*m;for(let i=0;i<core;i++)E.push([i,(i+1)%core]);
 for(let i=0;i<m;i++){let a=core+4*i;for(let j=0;j<4;j++)E.push([a+j,a+(j+1)%4]);for(let k=0;k<r;k++)E.push([2*(r*i+k),a+2*k]);}
 const es=E.map(([u,v])=>(1<<u)|(1<<v)),all=(1<<n)-1,M=new Map, N=new Map;
 function nu(U,D){if(!U)return 0;const key=[U,D].join();if(N.has(key))return N.get(key);let v=U&-U,b=nu(U^v,D);for(let j=0;j<es.length;j++){let w=es[j];if((D>>j&1)===0&&(w&U)===w&&(w&v))b=Math.max(b,1+nu(U^w,D));}N.set(key,b);return b;}
 function f(U,D,e){if(!e)return nu(U,D);const key=[U,D,e].join();if(M.has(key))return M.get(key);let b=0;for(let j=0;j<es.length;j++){let w=es[j];if((D>>j&1)===0&&(w&U)===w)b=Math.max(b,Math.min(1+f(U^w,D,e),f(U,D|(1<<j),e-1)));}M.set(key,b);return b;}
 function stat(e,j=0,D=0){if(!e)return nu(all,D);let a=n;for(;j<=E.length-e;j++)a=Math.min(a,stat(e-1,j+1,D|(1<<j)));return a;}
 let ans=[];for(let e=0;e<=m;e++){let a=f(all,0,e),b=stat(e);if(a!==(r+2)*m-e||b!==(r+2)*m-Math.floor(e/2))throw Error(JSON.stringify({m,r,e,a,b}));ans.push([e,a,b]);}
 return ans;
}
return [test(2,1),test(2,2)];})();
if(JSON.stringify(answer)!=="[[[0,6,6],[1,5,6],[2,4,5]],[[0,8,8],[1,7,8],[2,6,7]]]")throw Error(JSON.stringify(answer));
console.log(answer);
```

Archive transfers: [moonshine open-leg chunk transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) suggests keeping all cross-block use under one marked capacity; [the near-full mixed-wheel decoder](https://github.com/eliottcassidy2000/math/commit/a294533c2c70fa33b442c53128a638e45a235863) suggests handling the residual sites separately after the paired phase; [the 8–9 square-sum endpoint lift](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) motivates marking two actual ports rather than asserting that a connector preserves all matchings. A next target is to preserve a linear gap in a 3-connected regular query graph, rather than a family with named two-edge cuts.

## Arbitrarily high vertex connectivity, still one below the degree bound

The two-port construction is not a connectivity limit. Fix d≥2 and take infinitely many m such that s=dm/2^(d−2) is an integer at least two. Choose the connector core C_(2s) Cartesian-product Q_(d−2), with Q the hypercube. Its shores each have dm vertices. It is d-regular and has d explicitly disjoint perfect matchings: the two alternating cycle matchings and the d−2 cube-coordinate matchings. This core is d-vertex-connected. Indeed doubling a k-connected graph on more than k vertices across a perfect matching raises its vertex connectivity to at least k+1: under at most k deletions either both layers remain connected and some rung survives, or all k deletions hit one layer and the other remains intact, providing a rung to every surviving vertex of the damaged layer. Induct from the cycle.

Attach each K_(d,d) gadget by d disjoint bridges from its full port shore to its own d distinct hubs on one core shore. The whole graph is d-vertex-connected: fewer than d deletions leave core and each gadget internally connected, and cannot sever all d disjoint links of any gadget. Its maximum degree is d+1 on 4dm vertices. The cap of dm hub-using pair successes is unchanged in kind; it does not grow with the number of links beyond the number of hubs. The preceding arguments give exact online 2dm−e and static 2dm−floor(e/d) for 0≤e≤m. In particular a bipartite 3-connected graph of maximum degree four has an exact linear penalty. This does not assert full regularity: adding the remaining degree-completion edges on the unauthorized shore would destroy the existing accounting proof.
