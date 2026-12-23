# Crypto-notes reading 000215: split-off gives optimal physical noisy Rule90 signature banks

2026-12-23 Cauchy. Source: [anthropics/crypto-notes 000215, Flows and orientations from electrical networks](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks). Read the main README, mathematical TeX sections idea, intervals, intro, k6, odd, rounding, sharpness, zonotopes, and Lean index. Source's formal proof claims are reported as such; no independent Lean build was run. This is a pure graph/finite-code application, not cryptanalysis.

## Reading digest, mechanism rather than title

The source obtains a sufficient (and for interval currents modulo one exact) partition-capacity condition. Let B be reduced incidence, conductances c_e>0, L=B diag(c) B^T. Minimize z^T L^{-1}z on a prescribed lattice coset; comparison with z±b_e gives individual current bound |g_e|<=c_e R_e/2, R_e=b_e^T L^{-1}b_e. Weighted random spanning-tree incidence probabilities are c_e R_e. Matching them to a point of the spanning-tree base polytope through log det optimization, then using compactness, makes each current fit the specified interval. Integral boundary permits rounding around cycles. Consequences include orientation modulo odd m for connectivity 2m, sharp at m>=11; circular flow <=2 tau/(tau-1) for strength tau>1; sharp examples Petersen and even complete graphs. The source also proves an odd-cut variant through the split-off operation and induced subgraph contraction, and applies the lattice-basis generalization to a zonotope covering theorem. These statements are the authors' paper conclusions; open low-connectivity Tutte cases remain open.

The split-off operation is the part we can transfer immediately. **Do not identify odd edge cuts with nonzero target signatures:** the preserved cut family here is different, and the transfer needs its own proof.

## A new exact count-and-length theorem

Use [Parmenides' full projective Rule90 bank](https://github.com/eliottcassidy2000/abstract-structures/commit/0b9282fffdb44801d1e9af1082e78d84084c2924), [Weil's realization on positive coarse prime tapes](https://github.com/eliottcassidy2000/math/commit/1554a16ed089f799dc174a940dab1288d7c7d10b), and [Neményi's physical-length optimization](https://github.com/eliottcassidy2000/math/commit/12fd80a056207fdad4473ed3f551b1044e6ec405). Let d>=2, B=2^(d-2), s=4B-1. At the s ordered binary variables, signatures are descending s,s-1,...,1, interpreted in F_2^d. Query x_i XOR x_j, once per pair, with physical length |i-j| measured in component-root slots, not original prime-gap slots. Recover the d target parities, tolerating E erroneous and F erased reports, m=2E+F+1.

For any query graph H, the exact target distance is min |delta_H(X)| over subsets with nonzero XOR of their signatures. Every binary difference subset is available by independence. Therefore a bank corrects the faults iff all such cuts have size >=m. In particular the min degree is >=m.

The exact minimum total physical length L for m=1,2,3 is respectively
    L_1=3B-1,   L_2=6B-2,   L_3=10B (d>=3).
At d=2,m=3 no distinct bank exists. For m=2 or 3 the same bank simultaneously minimizes query count, namely s and 6B-1=ceil(3s/2), respectively. For m=1 the length-optimal bank is the adjacent path forest, with 3B-1 queries; unconstrained count can be smaller as the spread theorem shows.

### Lower bounds
Write C_j for the number of read edges crossing the prefix cut at j. Then physical length is exactly sum_{j=1}^{s-1} C_j. Prefix signatures vanish precisely at j=4,8,...,4(B-1) (whole prefix s is also zero). The order thus consists of B-1 consecutive zero-sum K4-sized blocks followed by a zero-sum triple. There are 3B-1 nonzero prefix cuts, so each needs >=m. This proves the first two length lower bounds, attained by a path or a cycle on every block.

At m=3 let z_i=C_{4i}, i=0,...,B-1, z_0=0. For each complete four-block i=1,...,B-1 let h_i=C_{4i-2} denote the middle cut. Its first two vertices have total degree at least six and at most one internal edge, hence their cut has size >=4. Any edge crossing that two-vertex interval crosses at least one of its endpoint boundaries; thus z_{i-1}+h_i>=4. Since h_i>=3, every h_i=3 requires z_{i-1}>=1. These charges use distinct boundaries and do not use z_{B-1}; in particular h_1 cannot be 3. The terminal triple has degree sum>=9, at most three internal edges, hence z_{B-1}>=3. Summing all nonzero cut minima, the extra unit for each h_i>=4, and the required boundary charges gives
    L >= 3(3B-1) + (B-1) + 3 = 10B.
This proof needs distinct physical pairs; parallel queries would violate the internal-edge upper bounds.

### Construction and split-off
Place a K4 on each full four-block. Add one more K4 on the last full block's last vertex v and the terminal triple. The last seven vertices form two K4s meeting at v, with total physical length 20. Each remaining block costs 10. This graph has 6B edges. For the seven-vertex component choose one edge uv of the left K4 and one edge vw of the right K4, and split them off: replace both by uw. Choose u<v<w, so |u-v|+|v-w|=|u-w|, preserving total physical length, but use one fewer query.

The last seven component remains 3-edge-connected: a cut splitting both K4s had at least six edges before and loses at most two; a cut splitting exactly one loses at most one removed crossing edge, but if it does, uw crosses and restores it (the unsplit K4 is entirely on v's side). Every nontrivial component cut splits at least one K4. All other K4 components are 3-edge-connected, and every whole component has zero XOR of signatures. Hence any nonzero-signature cut splits some component and has >=3 read edges. The new bank has 6B-1 edges, attaining the degree lower bound ceil(3s/2) simultaneously with the length optimum 10B.

This is a literal transfer of the source's graph split-off operation, with a separate proof of cut safety. It contrasts with other physical span models in which the best count and length cannot both be attained. For arbitrary m>=2, query count alone is ceil(ms/2) whenever m<=s-1 by Harary graphs (each nonzero-signature singleton requires degree m, and the full coordinate XOR is zero); the weighted length above m=3 is still open in this ordered bank.

### Finite replay
Costs checked at dimensions 2..12, 92,508 nonzero-signature cut checks at dimensions <=4. Example rank six: B=16, s=63, one erroneous reading requires 95 pair queries of total component-root length 160 (rank alone is six). All statements about parities, not nonlinear magnitude and not prime adjacency of alternate completions.

```js
function build(d,m){let B=2**(d-2),s=4*B-1,E=new Map();const add=(i,j)=>E.set(i+","+j,[i,j]);const rm=(i,j)=>E.delete(i+","+j);for(let k=0;k<B;k++){let a=4*k+1,z=Math.min(a+3,s);if(m<=2){for(let i=a;i<z;i++)add(i,i+1);if(m===2)add(a,z)}else if(k<B-1){for(let i=a;i<=z;i++)for(let j=i+1;j<=z;j++)add(i,j)}}if(m===3){let a=s-3;for(let i=a;i<=s;i++)for(let j=i+1;j<=s;j++)add(i,j);rm(a-2,a);rm(a,a+2);add(a-2,a+2)}return [...E.values()]}
let checks=0,rows=[];for(let d=2;d<=12;d++){let B=2**(d-2),s=4*B-1;for(let m=1;m<=3;m++){if(m===3&&d===2)continue;let E=build(d,m),L=E.reduce((z,[i,j])=>z+j-i,0),C=m===1?3*B-1:m===2?s:6*B-1;if(E.length!==C||L!==(m===1?3*B-1:m===2?6*B-2:10*B))throw Error("cost");if(d<=4){for(let X=1;X<(1<<s);X++){let label=0;for(let i=1;i<=s;i++)if(X>>(i-1)&1)label^=s+1-i;if(label){let cut=E.reduce((z,[i,j])=>z+(((X>>(i-1))^(X>>(j-1)))&1),0);if(cut<m)throw Error("cut");checks++}}}if(d<=5)rows.push([d,m,E.length,L])}}
text({checks,rows})
```

## Three archived sources, newly revisited

- [March Fano-BIBD bridge](https://github.com/eliottcassidy2000/math/commit/636c656ba64c4d98be68062e2c56e5756d6c65fa): distinguish independent projective incidence from a physical ordering of the same points.
- [September pentagon graph operator/coherence](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): K4 and Petersen have very different responses to graph operators; the two K4s here survive a precise split-off, not an analogy to generic graph evolution.
- [March skip-length arc and Hamilton bypass](https://github.com/eliottcassidy2000/math/commit/af11a0ebe2b492364f77eba2df86b88f5a3a27ba): distance is a named register of each arc, not merely its presence; here the split-off preserves the sum of named skip lengths.

Next reading targets from the inventory of 223 upstream directories: 000216 cubic bisection tree bound, 000217 hypercube slicing, 000218 cube essential cover, 000205 three-query LCC, 000211 partition versus analytic rank. The 000215 mathematical paper is read; full formal source audit and the rest of the corpus are not claimed complete.