# The full two-pulse Golay excursion law

[Euler's identity witness](https://github.com/eliottcassidy2000/math/commit/da6846fc256db9f4c8c367f333998a58c20fd5e3) gives height eleven for a two-carry return to the identity. The [exact amplitude result](./kaczynski_golay_exact_two_pulse_centroid_transport_20261212.md) prices every admissible opposite pulse pair. The two can now be combined for **every centered target and every prescribed unsigned amplitude**: the shortest two-pulse word can always attain the least possible longest excursion at the same time. This is special to the two-pulse budget and does not identify either quantity with the number of charged joins.

An excursion length means the largest number of consecutive off-center internal nodes along one branch. A carry is the local centroid difference, not the test that the node is off-center. Leaves are the eleven centered pairs. The tree must use exactly once each of a and −a as local carries in Z/23; other local carries must be zero.

The following table gives the least excursion length for the indicated centered exponent in the primitive pair base, for each unsigned a=1,...,11. A dot means impossible as in the amplitude table. The **same tree can attain the corresponding minimum leaf count** of that earlier table.

| root exponent | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 |
| 1151 | 10 | · | · | · | · | · | · | 12 | · | · | · |
| 1008 | 10 | 10 | 4 | 10 | 10 | 10 | 10 | 8 | 10 | 4 | 10 |
| 79 | 10 | 10 | 9 | 2 | 10 | 10 | 4 | 4 | 10 | 10 | 8 |
| 1415 | 4 | 13 | · | · | 8 | · | 10 | · | · | · | · |
| 1917 | 10 | 10 | 10 | 10 | 10 | 10 | 10 | 10 | 10 | 10 | 10 |
| 177 | 8 | 10 | 3 | · | · | 13 | · | 8 | 3 | · | · |
| 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 1939 | 4 | 10 | 10 | 10 | 8 | 5 | 10 | 10 | 10 | 10 | 4 |

## Why the tree reduces to two paths and a centered continuation

A zero-carry subtree always returns a pair syndrome when it has no charged joins: an induction on the [pair-to-heptad rule](./kaczynski_golay89_exact_centroid_carry_law_and_heptad_bridge_20261212.md) gives this, and such a subtree can be replaced by one leaf. A subtree with just one pulse of sign h has centroid h. The off-center segment of that subtree is therefore a *single chain*. Its first node joins two clean pairs with resulting centroid h. Each later node appends one clean pair, keeps centroid h, and contributes no local carry. Thus a breadth-first search on exponent addresses with centroid h gives the shortest chain length d_h(x) to each possible off-center state x. A chain of length d has d+1 leaves; the shortest chain minimizes excursion and leaf count simultaneously for a fixed sign and end state.

At the first centered node containing both pulses, there are just two possibilities.

- The pulses are nested: a single off-center chain joins a pair and returns to the center. That join supplies the second pulse. The cost of the seed is (d_h(x), d_h(x)+2) in (excursion, leaves).
- The pulses are in separate children: two opposite-centroid chains join into center with zero local carry. The seed cost is (max(d_a(x),d_(−a)(y)), d_a(x)+d_(−a)(y)+2).

All ancestors of that return are centered and can only append pair leaves with zero local carry. Therefore, for each excursion bound, seed its allowed centered return addresses with the costs above and take ordinary shortest paths along centered pair additions. Compare these minima with the unrestricted leaf minimum by trying all excursion bounds that occur among the two one-pulse searches. No arbitrary truncation in tree depth or length is used.

Here is a compact replay that takes the exponent-to-centroid array c, modulus M=2047, and the nine representative exponents from the [two-pulse certificate](./kaczynski_golay_exact_two_pulse_centroid_transport_20261212.md). Lexicographic labels (excursion,leaves) suffice on the centered continuation because each step preserves the first coordinate and adds one to the second. The separate scalar shortest-path pass checks simultaneity against every feasible seed without an excursion restriction.

```js
const P=Array.from({length:11},(_,i)=>1<<i);
function chain(h){
  const d=Array(M).fill(Infinity),Q=[];
  for(const x of P)for(const y of P){
    const e=(x+y)%M;
    if(c[e]===h&&d[e]===Infinity){d[e]=1;Q.push(e);}
  }
  for(let k=0;k<Q.length;k++)for(const y of P){
    const e=(Q[k]+y)%M;
    if(c[e]===h&&d[e]===Infinity){d[e]=d[Q[k]]+1;Q.push(e);}
  }
  return [d,Q];
}
function solve(a){
  const [d,L]=chain(a),[f,R]=chain(23-a),seeds=[];
  const add=(e,u,n)=>{if(c[e]===0)seeds.push([e,u,n]);};
  for(const x of L)for(const y of P)add((x+y)%M,d[x],d[x]+2);
  for(const x of R)for(const y of P)add((x+y)%M,f[x],f[x]+2);
  for(const x of L)for(const y of R)
    add((x+y)%M,Math.max(d[x],f[y]),d[x]+f[y]+2);
  function run(priority){
    const D=Array.from({length:M},()=>[Infinity,Infinity]),Q=new Set();
    const less=(a,b)=>a[0]<b[0]||a[0]===b[0]&&a[1]<b[1];
    function put(x,u,n){
      const z=priority?[u,n]:[n,u];
      if(less(z,D[x])){D[x]=z;Q.add(x);}
    }
    for(const s of seeds)put(...s);
    while(Q.size){
      let x=-1;for(const y of Q)if(x<0||less(D[y],D[x]))x=y;
      Q.delete(x);const [u,n]=priority?D[x]:[D[x][1],D[x][0]];
      for(const p of P){const z=(x+p)%M;if(c[z]===0)put(z,u,n+1);}
    }
    return D;
  }
  const E=run(true),L0=run(false);
  for(let e=0;e<M;e++)if(E[e][1]!==L0[e][0])throw Error("objectives disagree");
  return E;
}
const all=Array.from({length:11},(_,i)=>solve(i+1));
console.log(reps.map(e=>all.map(A=>Number.isFinite(A[e][0])?A[e][0]:null)));
```

The one-pulse asymmetric rails are visible here: for amplitude +1 the square line has 58 states and extends through depth 13, while its nonsquare opposite has just two states, of depths 1 and 2. Frobenius transports this distinction to any amplitude pair. This is a finite result about a fully specified repair rule, not a height bound for an absolute shtuka or a result for unrestricted Erdős #592.

Archive lenses: [the Golay winding lift](./kaczynski_golay_torus_every_integer_winding_and_exact_23_inventory_20261212.md) makes a legal path rather than only a homology count; [the Pisano ramified seam](./absolute_pisano_ramified_phase_20261209/README.md) separates a visible phase from the hidden repair route; [the nested endpoint Darby schedules](./kaczynski_erdos592_darby_exact_exterior_one_endpoint_conflict_cliques_20261212.md) motivate keeping the exact stage at which a marked region can be closed.
