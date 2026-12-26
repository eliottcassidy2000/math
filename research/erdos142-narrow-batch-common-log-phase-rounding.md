# Narrow right batches have sublinear vertex-cover rounding loss (Erdős #142)

**PROVED.** This is a magnitude/width refinement of the [dyadic-odd core](https://github.com/eliottcassidy2000/each-problem/commit/a79b9285a98bad9ce57ecd91301feff93aa13e38), independent of any congruence restrictions on the batch. It explains why the [constant-relative-size product examples](https://github.com/eliottcassidy2000/each-problem/commit/a9c0ee9e8c058a8c7dd6d0fe685cfb0c8f1befbb) require wide batches for their linear rounding gap. The signed-mean and cheap-batch existence problems remain open.

Let A ⊂ [0,N) and B ⊂ [N,∞) be finite 3-AP-free integer sets, B nonempty. Delete every forced old site 2b−b' (b<b' in B). Write G for the graph on remaining old sites with a<a' adjacent iff 2a'−a∈B. Give vertices arbitrary nonnegative deletion weights w. Set x=min B, h=max B−x and d(a)=x−a>0. If F is the half-valued set of an optimal half-integral LP solution, then
```
0 ≤ τ_w(G)−τ*_w(G)
  ≤ (1/2) ∑_{a∈F} w(a) min(1,log₂(1+h/(2d(a)))).
```
The same inequality with the full vertex set is valid, without computing the LP. Forced deletions add the same bill to both objectives.

## One shared dyadic phase

Choose θ uniformly on [0,1). Color the deficit v by floor(log₂ v+θ) mod 2; delete v if the interval [log₂ v+θ, log₂(v+h/2)+θ] crosses an integer boundary (equivalently its endpoint floors differ). Each old-pair edge from deficits u>v obeys u=2v+e, with the *actual* e∈[0,h]. If v survives, floor(log₂ u+θ)=1+floor(log₂(v+e/2)+θ)=1+floor(log₂ v+θ). Therefore the remaining graph is bipartite, irrespective of how the edges correlate. The probability of deleting v is exactly min(1,log₂(1+h/(2v))); no independence among vertices is used. One shared θ has deletion weight at most the expected weight. This is a deterministic weighted odd-cycle transversal, found by sweeping finitely many phase endpoints.

Apply it only to F. An optimal LP can be chosen half-integral: in the subgraph of coordinates strictly between 0 and 1 joined by tight constraints, any bipartite connected component admits a small alternating ± perturbation, contrary to extremality; an odd tight cycle forces one-half throughout its component. All edges touching zero coordinates meet full coordinates. Take the LP's full vertices, all transversal vertices in F, and the lighter of the two color classes on each surviving component of G[F]. Its cost is no more than the LP bill plus half the transversal cost. This proves the inequality.

## Uniform little-o at actual interval-max scale, no regularity assumptions

For h=0 the graph is bipartite. For integer 1≤h≤N let q=ceil(N/h), and group sites by N−a in successive blocks of length h. Since d(a)≥N−a and each such block is AP-free, unit weights give
```
τ−τ* ≤ (r₃(h)/2) [1 + H_{q−1}/(2 ln 2)],
```
where H_j=∑_{k=1}^j 1/k, H_0=0. Indeed the first block costs at most r₃(h), and block j≥1 has d>jh and log₂(1+h/(2d))≤1/(2j ln 2).

For h≤N/2, put m=floor(N/(2h)). Take maximum AP-free digit sets C⊂[0,h), D⊂[0,m). The product 2hD+C is AP-free in [0,N): a triple identity first splits into the two digits because the lower defect has absolute value ≤2(h−1)<2h, then each digit's AP-freeness makes the triple constant. Hence r₃(N)≥r₃(h) r₃(m). The ternary digits {0,1} give r₃(m)≥2^{floor(log₃ m)} (at m=1 use the one-digit zero point). Consequently
```
(τ−τ*) / r₃(N) ≤ [1+H_{q−1}/(2 ln 2)]/(2 r₃(m))
                  = O((h/N)^{log₃ 2} log(2N/h)).
```
In particular every sequence of right batches of span h=o(N) has rounding gap o(r₃(N)), uniformly even for nonmaximal A. Using stronger known lower bounds on r₃(m) improves this explicit rate, but no such bound is needed. The conclusion concerns span, not number of labels or proximity of the first label to the seam. A constant fraction gap as in the product examples requires h=Ω(N) along any sequence with that gap lower bound.

## Exact relation to batch benefit

Let M>max B, and let f be the number of forced old deletions. If A is near-extremal at M in absolute deficiency Δ=r₃(M)−|A|, then f+τ≥|B|−Δ follows by taking an integer cover and adjoining B. Thus the new uniform estimate gives f+τ*≥|B|−Δ−o(r₃(N)) when h=o(N). This removes wide-batch integrality gaps from this regime, without producing any cheap fractional batch, and does not establish either signed mean in the [actual interval-maximum problem](https://github.com/0thernes/erdos-142-frontier-dossier/issues/5).

## Cross-topic registers and replay

- [Exact weighted cut decoder](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-erdos142-dyadic-core-exact-weighted-cut-decoder-20261226.md): uses a small residue core as named branch choices; the new transversal is a physical size/phase certificate and does not need the residue core. Either transversal can feed the branch/min-cut formula.
- [Historical S641 section/bulk ledger](https://github.com/eliottcassidy2000/math/commit/8c511fdf69bfad3c2d222582dfd209d78ef18687): preserve the named section and charge only the broken seams. Here the colors are the section and the common-phase crossings the seam.
- [Log-phase Collatz occupancy](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-collatz-log-phase-rotation-reciprocal-budget.md): a common shift of a logarithmic read controls boundary arcs. This is a literal interval-crossing estimate here for a single affine doubling error, not a claim of a corresponding common-input law for positive Collatz trajectories.

Finite check (JavaScript, deterministic; checks the surviving-color claim, not the asymptotic proof):
```js
let checked=0,bad=0,seed=123456789;
const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/2**32);
const apfree=(A,x)=>!A.some(a=>A.some(b=>a!==b&&(a+b===2*x||2*a-b===x)));
for(let j=0;j<4000;j++){
 let N=5+Math.floor(rand()*60),W=Math.floor(rand()*N),A=[],B=[];
 for(let k=0;k<N;k++)if(rand()<.35&&apfree(A,k))A.push(k);
 for(let k=N;k<=N+W;k++)if(rand()<.35&&apfree(B,k))B.push(k);
 if(!B.length)continue;
 let x=B[0],h=B.at(-1)-x;
 A=A.filter(a=>!B.some(b=>B.some(c=>c>b&&2*b-c===a)));
 let V=A.map(a=>x-a),E=[];
 for(let a of V)for(let b of V)if(a>b&&B.includes(x+a-2*b))E.push([a,b]);
 for(let t of [.03125,.179,.413,.703,.9375]){
  let color=v=>Math.floor(Math.log2(v)+t)%2;
  let removed=v=>Math.floor(Math.log2(v)+t)!==Math.floor(Math.log2(v+h/2)+t);
  for(let [a,b] of E)if(!removed(a)&&!removed(b)&&color(a)===color(b))bad++;
  checked++;
 }
}
console.log({checked,bad}); // { checked: 18420, bad: 0 }
```
