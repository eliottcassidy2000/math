# Synchronized tournament layers: odd girth, leading simple-degree law, and signed spectra

Extend the [invertible two-tournament chart for self-converse classes](https://github.com/eliottcassidy2000/math/commit/19dbd744b41c16805ccdb05856da04daeefaeb18) to L≥2 ordered tournament layers on m sites, with an independent vertex color from Q available colors, all identified by the SAME relabeling. The graph moves flip one arc in one layer, leaving colors intact. Only L=2 is the preceding self-converse chart; L>2 is an abstract simultaneous layered carrier, not a claim of an analogous unfolding.

Write A for class count, E for distinct simple edges, B=binom(m,2), D=LB. For fixed L,Q and m→infty set p=2^[-L(m-2)]. The following mean-degree law holds:
```
2E/A = LB - 1_(L=2) B p/Q
       - 9 L (m-2) binom(m,3) p²/Q²
       + O_{L,Q}(poly(m) 2^(-3Lm)).
```
In particular for L≥3 even common twins do not generate a duplicate; the first deficit is a simultaneous triple. The L=2 specialization independently agrees with the second chart correction. There are no loops for any L≥2. Every even-L component is bipartite. For odd L≥3 the graph has *exact odd girth L* in each color-profile component with a repeated color; if every color is distinct, that component is a full cube and is bipartite. Statements about odd girth presume m≥2 and existence of the named repeated color.

## 1. Parity vector and minimum displacement

Fix label order. In each layer record the product of all upper-triangle arc signs, yielding a vector of L bits. A site permutation toggles either none or all bits according to its sign. A single flip toggles one. A loop would require one bit flip to equal a global complement or identity; impossible for L≥2. For a closed walk in the class graph, lift each step to a physical flip by conjugating the next representative. The final chart is a shared relabeling of the initial one. If L even, the product of the parity bits is invariant under all relabelings and flips negate it; hence bipartite. If L odd, an odd closed walk must change every layer parity, needing at least L flips. Choose a repeated-color pair adjacent in a transitive order in every layer (a common twin pair); flipping its internal arc once in each layer closes via that one transposition. Proper prefixes along this walk have distinct parity vectors modulo simultaneous complement, so this is an actual L-cycle, not only a closed walk. With no repeated color, labels are fixed by colors and the chart is the ordinary arc cube.

There is also a stronger signed-orbit statement. For a permutation sigma with h even vertex cycles, each even cycle contributes exactly one negative antipodal unordered-edge orbit in each layer. Other edge orbits have positive signed holonomy. An edge mismatch set must be odd on each negative orbit. Conversely any such parity-admissible choice of mismatch locations has exactly two initial signs on each orbit. Thus, if sigma preserves colors, its minimum total arc displacement over charts is exactly Lh. The doubled transposition in particular costs at least 2L, never radius two. For L≥3 even a single transposition cannot create parallel flips. This gives the absence directly from a signed-cycle invariant, not a particular orientation.

## 2. Leading simple-degree deficits, with uniform class weights

Near relabel distance is zero or two for a collision of distinct flips. For rank<=2 (rank = number of sites minus number of vertex-cycle partition blocks), the only nonidentity possibilities are one transposition, one 3-cycle or two transpositions; the latter two-pair permutation is excluded by the displacement law above. In L=2 one common twin pair, matching in color, gives one merge of its two layer flips. Probability is p/Q when L=2. Overlapping common twins still merge separate physical arc pairs, so are additive.

A 3-cycle on a named triple requires its three sites to have the same color (Q^-2). Its discrepancy in each layer is even. For total distance at most two the possibilities are exactly:
- All layers have a cyclic triple with uniform outside contacts. This event has probability p²/Q². The actual shared automorphism C3 groups three internal flips and three external contacts per exterior site in each layer, losing 2L(m-2) neighbors. Uniform CLASS weighting triples this to 6L(m-2).
- One layer has a cyclic triple with exactly one mixed outside contact, all other layers cyclic and uniform. Relative probability 3L(m-3) p²/Q². The two majority flips of the exceptional column give one duplicate; the minority flip gives just one neighboring class and its self-stabilization is not another duplicate.
- One layer is transitive on the triple, uniform outside, all other layers cyclic and uniform. Relative probability 3L p²/Q². The 3-cycle swaps the two adjacent flips in the transitive layer into the same nonloop class (they would be loop flips in a single-layer quotient). This is one genuine cross duplicate, not a common stabilizer.

These statements follow by inspecting the internal triangle distance (0 cyclic, 2 transitive) and each external binary contact word (0 if uniform, 2 otherwise). In the last two cases the same inverse rotations give only the one identified pair, and no actual common transposition can occur on the cyclic layer. A join-rank-two configuration composed solely of L=2 common twins adds their independent pairwise duplicate costs. Summing the triple contributions gives [6L(m-2)+3L(m-3)+3L]=9L(m-2) per named triple times p²/Q².

Remainder and class weight: use the [joint near-permutation partition tail](https://github.com/eliottcassidy2000/math/commit/5c6a8180f0971bb3dd463403aac53d648323a6a6). On a bounded union support with join rank>=3, each regular outside vertex has independent contact vectors in L layers and loses at least 3L bits; at most finitely many exceptions may violate an equality. For unbounded support signed pair-orbit counting bounds the at-most-two total discrepancies by poly(m)2^(-L times orbit loss), so the large-support tail is exponentially smaller after summing permutations. Color constraints can only reduce probabilities. Witness a join rank>=3 by at most three near permutations, append a true common automorphism as a fourth witness, and sum; this proves the stabilizer-weighted error O(poly(m)2^-3Lm) directly. The average common stabilizer is 1+O(poly(m)2^-2Lm); denominator correction multiplied by a rank-one term (L=2) first matters at rank three. For L≥3 denominator times the leading rank-two term first matters at rank four. This yields the asserted asymptotic.

Independent restricted-subgroup direct orbit checks, one exterior uniform column or one mixed column, through L=4:
- L=2: all cyclic uniform 4, one transitive uniform 24, one cyclic mixed 24.
- L=3: all cyclic uniform 8, one transitive uniform 72, one cyclic mixed 72.
- L=4: all cyclic uniform 16, one transitive uniform 192, one cyclic mixed 192.
Total 604 charts, zero discrepancies in exact neighbor minima, automorphism order, and absence of loops. This is a local verification; the weighted tail makes the expansion all-order in m.

## 3. All-radius return and weighted spectrum, with colors held fixed

For a vertex permutation of cycle type lambda, let c(lambda) be number of vertex cycles and z_lambda the centralizer denominator. Its unordered-edge orbits in ONE tournament layer have lengths ell and signed holonomies eps in {+1,-1}. Every color assignment fixed by the permutation is constant per vertex cycle, hence Q^c possibilities. A signed coordinate orbit of length ell contributes
    (1+z)^ell + eps (1-z)^ell
to the number of sign assignments by displacement: each allowed mismatch set has exactly two possible initial signs, and eps specifies its parity. Tensor this factor over L layers, always with the SAME permutation. The total class count is
    A=sum_(lambda all odd) 2^(L o(lambda)) Q^c/z_lambda,
with o the number of unordered-edge orbits. The uniform-class average Hamming-return polynomial (physical flip subsets returning to the same class) is exactly
    R(z)= (1/A) sum_lambda Q^c/z_lambda *
                      product_(ell,eps) [(1+z)^ell+eps(1-z)^ell]^L.
Indeed a labeled chart with a returning flip subset admits precisely G permutations taking it to the flipped chart, where G is its actual common stabilizer. Summing over permutations counts those returns with the right class weight. The constant coefficient is 1. Every even vertex cycle forces one negative factor per layer, so the first possible power is L times the number of even cycles, recovering displacement without local cases.

On the weighted quotient (retain the number of physical neighbor flips, normalize by D for random walk), the spectrum has eigenvalues 1-2k/D. Their multiplicities are coefficients of the signed Walsh trace
    M(u)=sum_lambda Q^c/z_lambda * product_(ell,eps) (1+eps u^ell)^L.
The Walsh basis on the arc cube carries the permutation sign product for each selected coordinate orbit. A support fixed by the permutation contains a full coordinate orbit or none; the identity basis on colors contributes Q^c. Averaging over the shared permutation projects to class-invariant functions, proving the formula. Algebraically R(z)=(1+z)^D M((1-z)/(1+z))/A, the Krawtchouk dual. Color moves are excluded; coloring states are degree-zero labels, not extra cube coordinates.

The components are precisely fixed color multisets: relabel to the same color arrangement, then traverse the arc cube. For all sites of one color no degree-one invariant survives; an endpoint exchange changes the sign of a marked arc. Degree two has multiplicity L² for m≥3: two distinct layers on the same unordered pair contribute binom(L,2), while a wedge oriented away from its shared head has an unordered pair of layers (possibly identical), contributing binom(L+1,2); disjoint edge supports vanish by an endpoint swap. At m=2 only the first term is available. For a fixed profile with a>=2 occupied colors, degree one has multiplicity L binom(a,2): a sign between two different colors can be oriented canonically, while monochromatic edges still cancel. Therefore the weighted gap above the constant subspace is 4/D in monochromatic components and 2/D in mixed-color components. This is not a claim about the simple graph spectral gap.

## 4. Replay and connections

```js
function multiAudit(L){
 const ps=[[0,1,2,3],[0,2,1,3],[1,0,2,3],[1,2,0,3],[2,0,1,3],[2,1,0,3]],E=[[0,1],[0,2],[1,2],[0,3],[1,3],[2,3]];
 let idx=Array.from({length:4},()=>Array(4));E.forEach(([a,b],k)=>idx[a][b]=idx[b][a]=k);
 let maps=ps.map(p=>{let t=new Int32Array(64);for(let x=0;x<64;x++)for(let i=0;i<6;i++){let [a,b]=E[i],u=p[a],v=p[b];if(((x>>i)&1)^(u>v?1:0))t[x]|=1<<idx[u][v]}return t});
 function pack(a){let z=0;for(let i=0;i<L;i++)z|=a[i]<<(6*i);return z}
 function key(a){let v=Infinity;for(let t of maps)v=Math.min(v,pack(a.map(x=>t[x])));return v}
 function check(a,expect,gexp){let base=key(a),S=new Set(),g=maps.filter(t=>a.every(x=>t[x]===x)).length;for(let i=0;i<L;i++)for(let j=0;j<6;j++){let b=a.slice();b[i]^=1<<j;let k=key(b);if(k===base)throw Error('loop');S.add(k)}if(6*L-S.size!==expect||g!==gexp)throw Error(JSON.stringify({L,a,expect,gexp,actual:6*L-S.size,g}))}
 let cnt=[0,0,0],cyc=[2,5],trans=[0,1,3,4,6,7];
 for(let z=0;z<1<<L;z++){let a=Array.from({length:L},(_,i)=>cyc[z>>i&1]);check(a,4*L,3);cnt[0]++;for(let j=0;j<L;j++){if(!(z>>j&1))for(let t of trans){let b=a.slice();b[j]=t;check(b,1,1);cnt[1]++}for(let c=1;c<=3;c++){let b=a.slice();b[j]|=c<<4;check(b,1,1);cnt[2]++}}}
 return {L,cnt,checks:cnt.reduce((a,b)=>a+b,0)}
}
```

[Two-layer leading correction](https://github.com/eliottcassidy2000/math/commit/852430f951cd851d4a634cd37d56018c66af0241) is the special case with Q=1 or 2. [Ordinary all-radius signed return](https://github.com/eliottcassidy2000/each-problem/commit/c08aec86e5ba30421aa7c956732839b17fa01f21) supplies the one-layer negative-orbit and spectral framework; tensoring requires one synchronization, not independent class folding. The [ordinary simple-edge third coefficient](https://github.com/eliottcassidy2000/math/commit/5c6a8180f0971bb3dd463403aac53d648323a6a6) retains a doubled-pair mechanism absent here. [Mixed-radix circuit dependence](https://github.com/eliottcassidy2000/math/commit/719c1252cd274492f40dc24a6aba4bfc7402cac0) is another instance where layer marginals do not determine a joint relation; here the parity vector detects an actual global odd circuit even though every individual layer can be toggled separately.

No full Hamilton-count relation or unfolding for L>2 is asserted.