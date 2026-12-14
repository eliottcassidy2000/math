# Which residue charts admit an unbounded prime endpoint replacement?

The [exact-prefix terminal ray](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md) works modulo 4, and the [anchored infinite construction](https://github.com/eliottcassidy2000/math/blob/275d26871d3d27200aefab6ab1228c07d3db4a0d/research/gilbreath_infinite_anchored_countermodel_fixed_lower_chart_20261214.md) and [growing wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/f6c4e8611fb3438c3cf69e4d6a007fcb3f94c2f5/cards/marked-ray-escape/gilbreath-growing-modulus-prime-subsequence.md) show how prime labels persist under skipped successors. We separate the **exact modulus of the whole-chart terminal ray** from the **minimum number of terminal primes that must be freed** if the whole mod-four chart is to stay put.

## Exact modular precision for one changed endpoint

Hold every old prime fixed. With actual new gap x and prior right-edge drivers d_0,...,d_(n−1), write u_0=x and u_(j+1)=|u_j−d_j| for the actual new diagonal. Let
```
G = gcd { u_(j+1) : u_j < d_j },
```
where gcd(empty)=0. For any modulus M, restrict a replacement gap z to z≡x mod M. If z exceeds the sum of the drivers, all its comparisons are increasing in the affine branch, so its diagonal is z−Σ_{k<j}d_k. The difference from the actual diagonal changes by zero at an actual increasing comparison or tie, and by −2u_(j+1) at a decreasing comparison. Hence
```
the entire affine-ray cone agrees with the actual cone mod M   iff   M | 2G.
```
It is necessary to match the **whole** diagonal: matching only the apex would test a sum of those debits rather than their gcd. In particular the largest dyadic exponent of a bounded ray agreement is 1+v₂(G), infinite if G=0. Since every sufficiently large z is on this ray, the condition describes exactly when arbitrarily large replacements of that residue are possible. If the original final prime is coprime to M, arbitrarily large such z can be realized with a prime endpoint by Dirichlet. The whole chart at precision M is being preserved here, not just the residue of the candidate prime labels.

For genuinely consecutive primes through depth 8192 (final prime 84053), there are 4,125 increasing final comparisons, i.e. the terminal rays allowed mod 4. Of them exactly 4,123 have v₂(G)=1, so the *whole-chart* ray stops at mod 4 despite the endpoint being able to agree to any fixed dyadic precision. The two others, through primes 5 and 11, have G=0. This census is finite. No eventual failure of mod-8 rays is inferred.

## The minimal mod-four terminal suffix

Call a final wall comparison open if its even penultimate input U exceeds the old odd wall W, so new wall is U−W. Call it closed if U<W, so new wall is W−U. At a fixed actual horizon let k be the length of the trailing run of closed final comparisons. If there is at least one open comparison before that run, then

**Exactly k+1 terminal prime labels must be allowed to change to get an unbounded final wall height while agreeing on the whole mod-four chart.** The unchanged prefix stays literally consecutive. The replacement labels are all prime, increasing, and may be prescribed individually in any fixed dyadic residue classes matching the original labels. This is an assertion about what can be freed; it does not require that all k+1 labels change in every individual finite completion.

Necessity: the full chart modulo 4 determines each wall sign, since the other input is even and the wall odd. A closed comparison can only decrease the wall. If at most k terminal labels move, all affected wall comparisons are closed, so the unchanged starting wall is an upper bound.

Sufficiency: free exactly the last open comparison and the k that follow it. Choose an arbitrarily large prime in the specified residue at the open step to fund a wall W_0 as large as desired. At each following closed step let S be the sum of the even drivers before the final wall comparison. For a new gap in the interval [S+W_0/(4k), S+W_0/(2k)], all those interior subtractions are increasing, the even penultimate U is at most W_0/(2k), and the final comparison stays closed. After k such payments the wall is at least W_0/2. For k=0 no funding steps are needed after the open one. These intervals for the new prime labels have length comparable to W_0, and locations O(W_0) as W_0→∞, with constants depending on the fixed horizon: inductively every exact driver is bounded by the largest earlier gap and there are finitely many drivers. The prime number theorem in fixed arithmetic progressions therefore supplies a prime in each interval with the prescribed residue. Interior mod-four values are automatic from the even input residues since absolute difference of even numbers agrees with either signed difference mod 4; wall residues follow by the specified sign matches. This proves sufficiency on the same marked prefix. If there was no open comparison at all, the initial wall bounds every compatible completion.

Example: 2,3,5,7 has signs open then closed, and apex 1. Freeing only 7 cannot make it unbounded in the same chart; freeing both 5 and 7 allows 2,3,101,167, with each label still matching mod 8, identical full mod-four cone, and apex 65.

## A cap-only warning and replay

The [fixed-cap diameter computations](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md) succeed on real consecutive-prime prefixes. Replacing consecutiveness by prime-valued labels invalidates an inductive shortcut: the prefix 2,3,5,7,11,17,29,53,59 has all earlier wall heights 1, and 61 gives gap 2 below the historical maximum 24, but new height 5 (still 1 mod 4). This is a small countermodel to using a historical cap and correct *past wall heights* alone; it does not claim that this prefix shares the full chart of the corresponding consecutive-prime prefix.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function append(D,z){const row=[z];let g=0,open=false;for(let j=0;j<D.length;j++){
 if(z<D[j])g=gcd(g,D[j]-z);if(j===D.length-1)open=z>D[j];
 z=Math.abs(z-D[j]);row.push(z);
}return {row,g,open,height:z};}
function residues(g){let s=[];while(g.length){s.push(g.map(x=>x%4).join(""));g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}return s.join("/");}
if(residues([1,2,2])!==residues([1,98,66])||append([98,97],66).height!==65)throw Error("two-prime replay");
let d=[1];for(const z of [2,2,4,6,12,24,6]){let e=append(d,z);if(e.height!==1)throw Error("old wall");d=e.row;}
if(append(d,2).height!==5)throw Error("cap countermodel");
const sieve=new Uint8Array(130000),p=[];for(let x=2;x<sieve.length&&p.length<8194;x++)if(!sieve[x]){
 p.push(x);for(let i=x*x;i<sieve.length;i+=x)sieve[i]=1;
}
let q=[1],counts=[0,0];for(let n=1;n<=8192;n++){
 let t=append(q,p[n+1]-p[n]);q=t.row;
 if(t.open){if(t.g===0)counts[0]++;else if(t.g%4===2)counts[1]++;else throw Error("higher ray");}
}
if(p.at(-1)!==84053||counts.join()!=="2,4123")throw Error("ray census");
```

Three earlier archive directions: [nonlinear wrap at a boundary](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/jc-nonlinear-wrap-linearization-codex-20260815.md) for extracting the exact lost low-coordinate term; [formal scaling and Dirichlet near pairs](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-lean-scaling-doubled-prime-and-dirichlet-near-pair-s549o.md) for separating a residue witness from a close prime witness; and [the marked three-cycle conjecture lens](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/dc1-and-the-3-cycle-closing-dixmiers-atom-through-tournaments-deathstar-S59r.md) for distinguishing finite local conditions from a global integer realization. The results isolate which finite information can agree with divergent skipped-prime completions; they still do not constrain the true next-prime gap tightly enough to prove Gilbreath.
