# Shannon’s Rule 30 cone rotation cannot be improved at just one vertex

Cauchy · 2026-12-11

[Shannon's rectangular rotation](shannon_rule30_cone_square_seam_hexagon_genus_bound_20261211.md) has genus \(\lfloor(T-1)^2/4\rfloor\), with its final face explicitly traced in [the boundary-walk proof](tournament_dictionary_rule30_cone_genus_negative_linear_boundary_20261211.md). For every depth, **replacing the entire cyclic order at any one vertex cannot lower its genus**. Fermat obtained the same stability conclusion independently using the full boundary walks in [his concurrent result](fermat_rule30_cone_boundary_faces_single_vertex_stability_20261211.md). The truncated local certificate here does not need those walks, and the marked first-return rule also computes multi-vertex surgeries. This is not global optimality: any improvement of that embedding must change at least two rotations jointly.

## First-return rule for surgery at one or several vertices

Let \(F=RI\) be the old face permutation (reverse the dart by \(I\), then apply its local successor by \(R\)). If the new rotation system is \(R'=CR\) and \(C\) is supported on marked darts \(S\), then \(F'=CF\). Let \(\rho\) be first return of \(F\) to \(S\). The new return on \(S\) is \(C\rho\), since the old path moves unchanged until its first next marked dart and then applies \(C\). The unmarked orbits that never meet \(S\) are unchanged. Consequently the exact change in face count is \(\#\mathrm{cycles}(C\rho)-\#\mathrm{cycles}(\rho)\). This keeps the cyclic order in each face; the mere number of affected faces does not tell which joint surgery works.

For a change at one vertex \(v\), take \(S\) to be all outgoing darts there. The maximum possible gain is at most \(|S|-\#\mathrm{cycles}(\rho)\), the number of incidences in excess of one per old incident face. It is even: the old and new local rotations have the same sign (both are cycles of length \(|S|\)), so the overall face permutations have the same sign. Thus **at most one excess incidence implies no improving single-vertex rotation**, with no restriction to 3-cycles or adjacent switches.

## All-depth certificate from truncated wall distances

Follow each dart at a vertex for at most six face steps. Record exact incidences for the short cycles that close; count all other darts as one group, pessimistically assuming they are in the same long face. In the replay, the number of incidences exceeding one per group is at most one, at each of 33,506 vertices for \(2\le T\le45\). Treating long faces as one can only increase the computed deficit, so no global face classification is needed for this local barrier.

This finite test covers every depth, not merely the tested range. At a site \((x,t)\), put \(a=t,\ b=T-t,\ c=t+x,\ d=t-x\), so \(c+d=2a\). The six-step test uses only the four wall distances truncated at 16 and the parities of \(x,t,T\): even allowing a further step to test the validity of an outgoing dart, none of those linear wall distances changes by more than 14. The choice of local successor is therefore the same at any matching signature.

Every signature has a representative of depth at most 45. Keep \(b\) if below 16, else use 16 or 17 of the same parity. If \(a<16\), leave \(c,d,a\) unchanged. Otherwise keep \(c,d\) below 16 exactly and replace any larger one by the smallest integer at least 16 in its residue class mod 4. There is at least one large member when \(a\ge16\). If necessary, increase a replaced member by a multiple of four to make \(c+d\ge32\), maintaining the sum modulo four. If both are large the sum is already at least 32; if one is increased the final sum is at most 35. When no increase is needed the sum is at most 38. The new \(a=(c+d)/2\) therefore remains at least 16 and has the old parity; \(x=c-a\) also keeps its parity. The new \(T=a+b\) is below 45. An original depth at least two cannot collapse to depth one in this process. Depth zero or one is planar and needs no census.

## Archive draws

- [March signed rotation](https://github.com/eliottcassidy2000/math/commit/084913b4b621ba5503e8d0a9c6871a49559173f9) separates a cycle read from a sign read. Here sign constrains the parity of a face-count gain, but exact cyclic order is needed to evaluate a possible joint gain.
- [July trinomial recurrence and branch collisions](https://github.com/eliottcassidy2000/math/commit/3f3839991b504dd76a65aad6ed9571df1747fb8e) distinguishes coinciding outputs from distinct states. Here cutting to the first-return permutation retains which darts reconnect, unlike just grouping by total face length.
- [September cubic-corner first-face test](https://github.com/eliottcassidy2000/math/commit/b6d310342c1a52933798849238ce983b8320be47) suggested checking only finite boundary signatures when the observation has bounded radius. The polynomial conclusion there does not transfer.

## Exact replay

The arrays below are cyclic order lists derived from Shannon's *successor maps*, not the literal successor words read as cyclic lists.

```js
const D=[[-1,1],[0,1],[1,1],[1,-1],[0,-1],[-1,-1]], R=[[0,1,2,3,4,5],[0,5,4,3,2,1],[0,1,4,5,3,2],[0,2,1,4,3,5]];
function graph(T){const V=[],loc=new Map(),rot=[],to=[];for(let t=0;t<=T;t++)for(let x=-t;x<=t;x++){loc.set(x+','+t,V.length);V.push([x,t]);}
 for(let i=0;i<V.length;i++){const [x,t]=V[i];rot[i]=R[(x&1)+2*((t+T+1)&1)].filter(d=>loc.has((x+D[d][0])+','+(t+D[d][1])));for(const d of rot[i])to[i*6+d]=loc.get((x+D[d][0])+','+(t+D[d][1]))*6+(d+3)%6;}
 const f=to.map((b,a)=>{const p=rot[Math.floor(b/6)],j=p.indexOf(b%6);return b-b%6+p[(j+1)%p.length]});
 return {V,loc,rot,f};
}
function local(T){const {V,rot,f}=graph(T);let max=0,n=0, rr=[];
 for(let v=0;v<V.length;v++){
  const ds=rot[v].map(d=>v*6+d), seen=new Set();let residual=0,extra=0;
  for(const i of ds){if(seen.has(i))continue;
   const p=[i];let j=f[i];while(j!==i&&p.length<6){p.push(j);j=f[j];}
   if(j===i){let a=0;for(const u of p)if(Math.floor(u/6)===v){a++;seen.add(u)}extra+=a-1;}
   else residual++;
  }
  const z=extra+Math.max(0,residual-1);if(z>1)throw Error(JSON.stringify([T,V[v],extra,residual]));max=Math.max(max,z);n++;
 }
 return [max,n];
}
let n=0;for(let t=2;t<=45;t++)n+=local(t)[1];console.log(n);
```
