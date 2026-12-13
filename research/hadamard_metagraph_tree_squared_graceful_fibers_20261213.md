# Four tournament tiling fibers, endpoint memory, and square-sum paths with actual distinct lengths

The [Rule 30 tile archive](../05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md) fixes the directed spine 0→1→2→3. In chord order (02,03,13), a 1 reverses the usual forward arc. There are three free bits. The partition into unrooted classes is precisely

| Class | Tiles | H | Automorphism order |
|---|---|---:|---:|
| transitive | 000 | 1 | 1 |
| triangle then sink | 100 | 3 | 3 |
| source then triangle | 001 | 3 | 3 |
| strong | 010,011,101,110,111 | 5 | 1 |

At any order a fixed-spine tiling is an isomorphism type of a tournament with a named Hamiltonian vertex word. Its fiber over T has H(T)/|Aut(T)| elements: every symmetry acts freely on vertex words, and reading the word as label order gives the normalized tiling. This is why the two triangle fibers have one rather than three. No union of sizes 1,1,1,5 has size four, so a balanced rule cannot descend to the bare classes. This is prior [marked-path mass](../session196/symmetry/PROOF.md), recorded here to fix which quotient the recursive rules use.

## Terminal memory versus complement memory

Grow a marked board by appending one new site to the spine and freezing the old last→new arc. The other n−1 incident bits are free; the tail-rooted isomorphism type (T,last) suffices for the exact law of the next rooted or unrooted state. It does not require remembering the full spine. However the unrooted class alone fails, already at four. With uniform incident bits the mean number of new cyclic triples is binom(n−1,2)/4 + indegree(last)/2: for pairs not involving the tail, each possible cyclic direction has probability 1/4; for pairs adjacent to the tail it requires an in-neighbor of the tail and one fair bit.

In fact even the last vertex's indegree does not determine the law. The eight extensions of each tile give four distinct unrooted child distributions over the five strong tiles. The only same-law pair is 110 and 101. They have isomorphic tail-rooted types, but horizontal complementation sends 110→001 (source with triangle) and 101→010 (strong). Therefore on order four the coarsest reader preserving **both** this one-step distribution and the unrooted complement outcome keeps every one of the five strong tilings distinct.

For general order define a finite-horizon recursive quotient: start with unrooted type; record the current color of the complement and the multiplicities of every child color when appending a vertex; refine until no block splits (put no outgoing growth at the chosen horizon). Repeating at longer horizons yields a monotone family of quotients. It is the coarsest partition respecting these exact reads at each fixed horizon: every legal quotient must refine the initial types and hence every subsequent refinement by induction. It is not asserted that the limiting partition is always the full mask.

A second two-ended recursion exactly records blue-line eligibility. For an order-n prefix (positions 0,…,n−1), extend to order n+1. Its n−1 newly free chords end at n. The corner 0n reflects to itself. Every other new chord must copy its preexisting reflected mate starting at 0. Thus there are exactly two blue extensions if the old suffix on 1,…,n−1 is reflection-symmetric, and zero if it is not. In particular the labelled blue count obeys B_(n+1)=2^(n−1)B_(n−1) for n≥2. And two overlapping length-(n+1) windows in order n+2 determine the large tile up to the one corner comparison. These are path-frame operations, not rules on naked isomorphism classes.

Exact order-four extension replay:
```js
function perms(n){const r=[];function f(p){if(p.length===n){r.push(p);return;}for(let i=0;i<n;i++)if(!p.includes(i))f(p.concat(i));}f([]);return r;}
const perms5=perms(5),perms4=perms(4),A0=[[0,2],[0,3],[1,3]];
function repr(n,E,p){let v=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(!E(p[i],p[j]))v|=1<<k;return v;}
const can=(n,E,pp)=>Math.min(...pp.map(p=>repr(n,E,p)));
const out=[];
for(let m=0;m<8;m++){
  const E=(i,j)=>i>j?!E(j,i):j===i+1||!(m>>A0.findIndex(([a,b])=>i===a&&j===b)&1);
  const R=can(4,E,perms4.filter(p=>p[3]===3)), bag={};
  for(let s=0;s<8;s++){
    const Q=(i,j)=>i>j?!Q(j,i):j<=3?E(i,j):i===3||!!(s>>i&1);
    const v=can(5,Q,perms5);bag[v]=(bag[v]??0)+1;
  }
  const bits=A0.map((_,i)=>m>>i&1).join("");
  out.push({bits,unrooted:can(4,E,perms4),R,endsIn:[0,1,2].filter(i=>E(i,3)).length,bag});
}
console.log(out);
```

## Why replacing the path by an arbitrary graceful tree does not transport the same metagraph

Any oriented spanning tree freezes n−1 arrows, so its completion cube has exactly the same dimension as the path cube. Complement the other arrows. **Every complement pair has a strong endpoint if and only if the oriented tree is a directed spanning path** (n≥3). In the path case its first–last chord closes the cycle on one side. In any other orientation, the tree has two sources or two sinks: a unique source and sink would put every vertex on the same unique undirected path between them. Two sources x,y cannot be joined by a frozen tree edge. Choose the free incidences so the first completion has x as a source and the second has y as a source; the common free edge x–y supplies opposite directions as required. Then neither is strong. Reverse the argument for two sinks.

There is nonetheless an exact bit-coordinate dictionary. A graceful labelling on 0,…,n−1 freezes one edge of every difference d. The remaining free length-d bank has n−d−1 chords, independent of shape, so mapping banks in order gives a complement-preserving cube isomorphism to the zigzag graceful path 0,n−1,1,n−2,… . It need not preserve the tournament seen after forgetting the tree. Moreover a graceful edge set can never itself be fixed by label reflection for n≥3: each reflected edge has the same unique length and would have to be fixed individually, so all edges would pair labels summing to n−1, a matching. One must transport the two reflection frames rather than treat them as the same.

This complements the [square-sum absorber tree](../05-knowledge/results/chanpak_graceful_ternary_20261115/SQUARE_TREE.md) and [edge-sum/edge-difference gauge](../01-canon/theorems/THM-2761-graph-edge-sum-discriminant-codegree-factorization-and-graceful-sign-gauge.md). A square-sum path's next step depends on its current endpoint and unused actual labels; a graceful extension also needs its unused edge differences. Gracefulness of the ranks of sparse labels is a separate test.

## An infinite exact construction with actual lengths

No square-sum tree on consecutive labels 1,…,n can be graceful for n≥3. The forced length n−1 edge has sum n+1, and the possible length n−2 edges have sums n or n+2. A nontrivial square has no neighboring square. This excludes **any** spanning tree, not just paths. But abandoning consecutive labels (without weakening the actual distances) gives an infinite positive family.

For odd m≥3 let T_k=k(k+1)/2, A=(1−m)/2, B=(3m−1)/2, L=3m−2 and K=5m−3. Use the two runs V_k=T_k+A(−1)^k and W_k=T_k+B(−1)^k. Their join is W_m=V_(m−1). Read
```
W_L, W_(L−1), …, W_(m+1), V_(m−1), V_m, …, V_K.
```
Every neighboring sum is a square, since T_(k−1)+T_k=k² and the alternating terms cancel. The forward V-run covers all even distances 2…4m−2 and all odd distances 2m−1…6m−5. The W-run covers the even distances 4m…6m−4 and the odd distances 1…2m−3. So the actual differences are precisely 1,…,6m−4.

There are no repeated vertices. Write m=2r+1. The V-run is increasing. Within W, the two parity subsequences are each increasing, and a collision across them would require a triangular-number difference 6r+2. If the indices differ by one this is too large (largest index 6r+1); if they differ by three or more it is too small (smallest used W-index 2r+2). Across the runs a collision of same-parity indices would require a difference 4r+1, smaller than the smallest nonzero two-step difference 4r+3. A collision of opposite parity would require a difference 2r+1, smaller than even the nearest possible one-step difference 2r+2 because every used W-index is ≥2r+2. Positivity follows from V_(m−1)=(m−1)²/2>0 and the W values in their two parity subsequences. This yields one path at every size **12r+3**, r≥1, with maximum label 50r²+24r+3.

The first word is
```
24,25,11,14,2,7,9,16,20,29,35,46,54,67,77.
```
It is a square-sum path on a sparse label set, not the square-sum Hamilton path on 1,…,15. In all orders it can freeze a directed spine with the strong complement property, using each length exactly once as an edge address.

## Certified small threshold for sparse actual labels

For any tree carrying both actual tests, with both odd and even edge lengths, there are adjacent edges of opposite parity in its connected line graph. Their square sums differ by at most the sum of their lengths, at most 2n−3. The smaller square root is therefore at most n−2. Writing a for the smallest vertex label, 2a+1≤(n−2)². The full label span is at most the sum n(n−1)/2 of all edge lengths. This puts a finite absolute cap on every possible label, even without demanding consecutiveness.

[Exact replay](hadamard_metagraph_tree_square_span_replay_20261213.cjs) under that bound finds no tree at n=3,…,10, and a tree first at n=11 with minimum height 21. Adding the degree-two restriction finds no path at n=11,…,14, and the first path at n=15 with the exact minimum height 77. The search takes one allowed edge of each difference, rejecting cycles and using at most n vertices; n−1 edges then force a spanning tree on exactly n used vertices. This is a finite statement plus the explicit infinite arithmetic family, not a proof of the usual square-sum or graceful-tree conjecture.
