# A Newton barcode for the last occurrences of a fixed maximum

The [cap-two contact theorem](https://github.com/eliottcassidy2000/math/blob/dd114d872054720e8ea2ad9d6444546ed0ee2c02/research/gilbreath-cap-two-first-hit-phase-transfer.md) reads one wall in an externally driven strip. The [cyclic cap-three extremizer theorem](https://github.com/eliottcassidy2000/math/blob/a990fe0fee8a03a8722af3552a398c0a511d0aca/research/gilbreath_cyclic_ducci_all_sizes_exact_extremizer_count_20261213.md) and [final-scale census](https://github.com/eliottcassidy2000/math/blob/69dd0cd302bc32f2528670623c79f37eee0f3852/research/gauss_gilbreath_ducci_final_scale_lucas_and_block_transfer_20261213.md) concern the whole ring but ask when a single scale is reached, or which scale survives. The distinct question here is how much information about a specified old ceiling survives at each depth. It has a simultaneous linear normal form at every integer cap, then an explicit compound-Poisson law in a synthetic model.

## Fixed intermediate sites, arbitrary integer cap M≥2

Let x_i lie in [0,M]. A site is clean if x_i∈{0,M}. Prescribe the positions of all intermediate sites, and optionally their exact values; vary the clean sites independently as bits z_i=x_i/M. The height-M mask of the t-th absolute-difference row equals the Pascal/XOR mask on the all-clean windows of length t+1, and is identically zero at all other windows. For the cap-two case the clean sites are exactly the even sites. For cap three they are height 0 or 3, NOT the even sites.

For completeness, a cone with exactly one intermediate letter at an endpoint has an intermediate apex: following that endpoint's unique chain, the other apex is always 0 or M, so it acts as x↦x or x↦M−x. Now induct on any cone containing an intermediate: if both parents contain one, both parent heights are <M; if only one does, the original cone has exactly one intermediate letter and it sits at an endpoint. Either way the apex is <M. Clean cones are binary differences scaled by M. The argument works on a finite or infinite line. On a ring containing at least one intermediate, cut through such a site and lift the ring periodically to apply the same result to any cone, including those wrapping around it.

For a clean run of length L write Δ for the forward XOR difference and change coordinates to the **left-edge Newton bits** c_j=(Δ^j z)_0 for 0≤j<L. This unit triangular transform is bijective. At depth t the retained part of that run is exactly Δ^t z, a word of length (L−t)_+. Its own Newton transform is the tail c_t,…,c_(L−1). Thus all depths use **one** coordinate system: increasing depth just deletes the next grade of each run, without mixing runs, and the last depth with height M in a given run is its last nonzero grade. In particular, putting R_t=Σ_runs(L−t)_+ and K=Σ_runs L:
- Row t has 2^R_t possible maximum masks, all attained with fibers of size 2^(K−R_t).
- A clean assignment has permanently lost height M by depth t iff its R_t retained grades all vanish. Conditional on fair bits, this has probability 2^(−R_t).
- The rank drop R_t−R_(t+1) is exactly the number of runs of length >t: the rank profile recovers all the run lengths, but not their physical locations.
- For each nonempty retained run, a prescribed row t has a unique lift once its first t Newton grades are given. Actual cap-M masks at several depths can be prescribed iff they agree under successive XOR differences within their named runs; they do not cost the sum of the ranks.

Example: runs of lengths 3 and 2 separated by one intermediate site give ranks 5,3,1,0. Exactly four clean assignments have lost M by depth one, and sixteen by depth two. This count is the same with a separating height 1 or 2 at cap three. It does not say those triangles have the same height-two histories. A *pure* clean ring has no separator and instead uses the ordinary cyclic map (1+S)^t, not a length-N open run; its rank is N−min(t,2^v2(N)), by the multiplicity of 1 in X^N−1. See [Breuer on the binary Ducci dynamics](https://math.colgate.edu/~integers/h24/h24.pdf).

## Random clean-run threshold and cluster sizes

On a length-n tape take the clean tags iid with probability a∈(0,1); conditional on the tags take the clean bits independent fair. Nonclean heights may be arbitrary in {1,…,M−1}. Let t=t(n) be an integer depth and take a subsequence with n a^(t+1)→λ∈(0,∞). Then the number of height-M sites at depth t converges to a compound Poisson variable. Its Poisson rate for **nonempty** clusters is
```
ρ = (1−a) λ / (2−a).
```
The number of marks in one nonempty cluster is geometric on {1,2,…}, with success parameter 2(1−a)/(2−a). In particular the probability of having lost the old maximum by t tends to exp(−ρ). This is a subsequence law because integer depth causes lattice oscillations.

Proof: a run starts just after a separator. Except for negligible end effects, the number of starts with run length ≥t+1 converges to Poisson((1−a)λ), and their excess lengths E=L−t converge to independent marks with P(E=e)=(1−a)a^(e−1). Here is a direct factorial-moment justification. First fix a cutoff B on E. A prescribed interior start of type e≤B has probability (1−a)^2 a^(t+e). For k distinct starts separated by more than t+B+2 the tag windows are disjoint. There are n^k+O_k((t+B)n^(k−1)) such ordered tuples. Among the O_k((t+B)n^(k−1)) other tuples, those that can coexist have disjoint clean cores of length t+1, so their joint probabilities are at most a^(k(t+1)); their contribution vanishes. This proves joint Poisson convergence for types 1,…,B. The chance of an omitted longer run is at most O(n a^(t+B+1)), and edges have probability O(a^(t+1)) of contributing. Then let B→∞. Conditional on a run of excess length e, the row-t word is uniform on e bits by the Newton isomorphism, and distinct runs have independent words. Its count is Binomial(e,1/2). The mixed probability generating function is (1−a)v/(1−av), v=(1+z)/2. The mass at zero is (1−a)/(2−a); thinning and conditioning on a nonzero mark give the stated rate and positive-geometric law.

## What transfers

The [dyadic character tensor](https://github.com/eliottcassidy2000/math/commit/f78703745df793e6c019208b83f02148d0eddb0e) gives a different family of binary erasure ranks: it counts arbitrary selected probes at a fixed depth, whereas this direct sum is chronological and has a common coordinate flag. The [square-sum port insertion](https://github.com/eliottcassidy2000/math/blob/a919959b04ad258fad211efff33f73d7a55d882a/research/square-sum-marked-21-7-and-24-8-port-edits.md) similarly distinguishes preserving an entire fiber from matching one scalar, but uses forced edges, not XOR. The [uncapped wall restart](https://github.com/eliottcassidy2000/math/blob/85e0eda73fe1d28e59ac64f439b60200f9cea716/research/fermat_gilbreath_marked_k4_even_block_restart_20261213.md) explicitly needs integer quotients. Knowing the barcode of one ceiling cannot rule out **lower** orange heights once that ceiling dies. No iid hypothesis or uniform cap for actual consecutive prime gaps has been established here. The deterministic criterion is usable on any actually certified capped row, without a distributional assumption.

## Exhaustive replay (142,242 row cases)

```js
const abs=(x,cyc=false)=>Array.from({length:x.length-(cyc?0:1)},(_,i)=>Math.abs(x[i]-x[(i+1)%x.length]));
const lens=(p,cyc)=>{if(cyc){const d=p.indexOf(false);p=p.slice(d+1).concat(p.slice(0,d+1))}return p.join("").split("false").map(s=>s.length/4).filter(Boolean)};
let cases=0;
for(let M of [2,3,4])for(let n=1;n<=7;n++)for(let ring of [false,true])for(let v=0;v<1<<n;v++){
 if(ring&&v===(1<<n)-1)continue;
 const p=Array.from({length:n},(_,i)=>!!(v>>i&1)),counts=Array.from({length:n+1},()=>new Map());
 for(let w=v;;w=(w-1)&v){
  let x=p.map((a,i)=>a?M*(w>>i&1):1+i%(M-1));
  for(let t=0;t<=n;t++){
    let flags=x.map(h=>+(h===M)).join("");
    counts[t].set(flags,(counts[t].get(flags)||0)+1);
    if(t<n&&x.length)x=abs(x,ring);
    cases++;
  }
  if(!w)break;
 }
 const l=lens(p,ring);
 for(let t=0;t<=n;t++){
   let rank=l.reduce((s,z)=>s+Math.max(0,z-t),0);
   if(counts[t].size!==2**rank||[...counts[t].values()].some(a=>a!==2**(l.reduce((s,z)=>s+z,0)-rank)))throw Error([M,n,ring,v,t,l]);
 }
}
console.log(cases);
```
