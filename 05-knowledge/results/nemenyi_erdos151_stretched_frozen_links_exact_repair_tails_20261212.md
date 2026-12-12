# Stretched frozen links: exact repair cost and rare-event exponents

[Heraclitus's cactus barbell law](https://github.com/eliottcassidy2000/math/blob/6343734e5b818dfa3592ca45c5c218d061f16f2e/05-knowledge/results/heraclitus_erdos151_frozen_cactus_minimal_barbell_witnesses_20261212.md) gives the leading failure probability from shortest signed witnesses. The general subdivided-link model also has an exact law for *how many old signs one must change*. No cactus hypothesis is needed. The distance below is Hamming distance to frozen-apex extendibility, not a palette-reconfiguration route that must stay legal at each intermediate step, and not unrestricted Erdős #151.

## The exact private-path deletion rule

Take any finite loopless core multigraph. Replace each core edge e by an internally disjoint path of length l_e≥2. An old edge of sign t forbids equal spoke bits both set to t. As in the [theta endpoint rule](nemenyi_erdos151_frozen_apex_bipartite_corridors_and_theta_20261212.md), each whole path does one of three things: no constraint, the endpoint pair (0,(l_e−1) mod 2) forbidden, or its complement forbidden. The last two arise only for alternating signs, uniquely specified by their first bit. Call such a clause active.

Let w_e be the cheapest cost of changing one segment sign of path e (unit costs for ordinary Hamming distance). For the given frozen signs, **the least repair cost is the minimum total weight of currently violated active clauses, over assignments to the core vertices**. Equivalently it is the least weight of a set of active clauses meeting every unsatisfiable subcollection.

The lower bound follows by reading the core bits in any successful repair. A currently violated clause with those endpoint bits must have some changed segment. Distinct paths have disjoint segments. For the reverse bound, fix minimizing core bits. Break alternation on every violated path by flipping one cheapest segment; since l_e≥2 a flip creates an equal adjacent pair. The path then has no constraint, so it can be completed at the fixed core bits. Unchanged paths already admit those bits. The equivalence to deletion follows because a set of retained clauses is satisfiable exactly when it contains no unsatisfiable subcollection. In particular no optimal repair ever needs to create a new active clause.

## Exact distribution and stretched asymptotics

For independent fair physical signs, each particular active bit at e has probability x_e=2^{−l_e}; the inactive state has probability 1−2x_e. All edge states of the core are independent. If R(σ) is the reduced minimum-violation cost of a signed partial state σ, then

    Pr(repair cost ≥ r) = Σ_{σ:R(σ)≥r} ∏_{e active in σ} x_e ∏_{e inactive in σ}(1−2x_e).

Now fix integer lengths a_e and put l_e=a_eL for odd L tending to infinity, so parities remain fixed. Use unit repair costs, or fixed effective weights w_e. Let B_r be the smallest total Σ_{active e} a_e among states with R(σ)≥r. Let M_r count the attaining signed partial states. If none exists, the event is impossible. Otherwise

    Pr(repair cost ≥ r) = M_r 2^{−B_r L} + O(2^{−(B_r+1)L}).

For the proof, expand the exact distribution: at minimum weight every inactive factor tends to one with error O(2^{−L}), and all other weights are at least B_r+1. Distinct partial states here are disjoint events, not an independence assumption about overlapping witnesses. For r=1 and cactus H with a_e=1 this recovers 2M·2^{−bL}; beyond cacti the minimal witness can be tetrahedral or a different signed kernel. For r≥2, the optimum can require jointly present obstructions instead of just the shortest one.

## Eight paths: the exponents for one repair and two repairs differ

Join two terminals by four paths of length 3L and four of length 2L, with odd L. The four possible forbidden endpoint pairs have multiplicities n_00,n_11,n_01,n_10. The repair distance is exactly their minimum. One needed flip requires all four pair types to occur; minimum active length is 10L with 144 signed choices (choose a pair from each group and decide their two types). Two needed flips requires all eight paths to be active with balanced pairs in each group; this gives exactly 36 signed choices. Thus

    Pr(distance ≥ 1) = 144·2^{−10L} + O(2^{−11L}),
    Pr(distance ≥ 2) = 36·2^{−20L},
    Pr(distance ≥ 3) = 0.

All path lengths are at least two and their interiors are disjoint, so the construction has a simple triangle-free link. The replay checks 1,024 physical sign assignments in the smaller four-path theta by comparing direct extendibility plus a Hamming hypercube BFS against the reduced formula. It also checks all 6,561 reduced states of the eight-path example.

## Archive readings
- The **36** two-repair signed states match the **36** edges of the [four-label permutohedron in March's 24-cell comparison](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e). Both carry label symmetries, but neither count explains the other.
- Gauss's **21** clean plane inputs echo March's [forbidden Hamilton-path count 21](https://github.com/eliottcassidy2000/math/commit/8081fe5eccdf2182525c76dbb4f481b3f71d3461). One is a table size, the other an excluded tournament count. The concrete shared move is to retain endpoint reads and solve the internal completion separately, as the path deletion rule does.

```js
const lens=[3,3,2,2], offsets=[0,3,6,8], E=[];
let n=2;
for(const l of lens){
  let u=0;
  for(let j=1;j<l;j++){E.push([u,n]);u=n++;}
  E.push([u,1]);
}
function reduced(signs,lens,offsets){
  const C=[0,0,0,0];
  lens.forEach((l,i)=>{
    const t=signs>>offsets[i]&1;
    for(let j=1;j<l;j++)if((signs>>(offsets[i]+j)&1)!==(t^(j&1)))return;
    C[t+2*(t^((l-1)&1))]++;
  });
  return Math.min(...C);
}
const D=new Int8Array(1<<E.length);D.fill(-1);
const q=[];
for(let f=0;f<D.length;f++){
  for(let s=0;s<1<<n;s++)if(E.every(([u,v],j)=>{
    const t=f>>j&1;return (s>>u&1)!==t||(s>>v&1)!==t;
  })){D[f]=0;q.push(f);break;}
}
for(let j=0;j<q.length;j++)for(let e=0;e<E.length;e++){
  const w=q[j]^(1<<e);if(D[w]<0){D[w]=D[q[j]]+1;q.push(w);}
}
let two=0,oneMin=0;
for(let f=0;f<D.length;f++)if(D[f]!==reduced(f,lens,offsets))throw Error("physical distance");
for(let z=0;z<3**8;z++){
  let q=z,c=[0,0,0,0];
  for(let j=0;j<8;j++){const t=q%3;q=Math.floor(q/3);if(t)c[2*(j>=4)+t-1]++;}
  const need=Math.min(...c);
  if(need===2)two++;
  if(need>=1&&c.every(x=>x===1))oneMin++;
}
if(two!==36||oneMin!==144||D.filter(x=>x===1).length!==4)throw Error("tail counts");
console.log({physical:D.length,reduced:3**8,two,oneMin});
```
