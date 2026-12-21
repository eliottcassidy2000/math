# A sharp read budget for Selfridge's cover after Pascal folding

The [previous sparse-hole analysis](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/hardy_sierpinski_wheel_sparse_hole_recovery_20261213.md) finds collisions between different missing-divisor sets after Rule 90. Here the new question is exactly how many physical raw bits restore the whole set, including a general fixed number of faulty readings. The scope is the seven named guards of the 78,557 certificate, not arbitrary covers or a proof of leastness.

## Result

Let h(n) be 1 if no retained guard covers exponent n, for n modulo 36, and let D=1+T for the cyclic unit shift T acting on binary words. Read the entire D^d h **without faults**. A supplemental fixed bank can read any distinct named positions of h, once apiece. Allow e wrong and s flagged-erased supplemental bits, and put b=2e+s+1. Then the exact supplemental budget is:

| Depth d | Minimum | Possible if and only if |
|---|---:|---|
| 1 | b | b ≤ 36 |
| 2 or 3 | 2b | b ≤ 18 |
| ≥4 | 3b | b ≤ 9 |

Depth zero needs no supplement. In particular, for symmetric Rule 90, T^(-1)D^2, the first round needs two noiseless reads, and every later round needs three. At later rounds one may read positions 0,1,3 or 1,2,3; never choose a triple omitting phase 1 or phase 3. The first row has 124 distinct observations, the next two have 108, and every later row has 92, out of 128 possible deletion sets. The all-zero silhouette can hide a nonempty deletion first at 7 deleted guards after one Pascal step, at 6 after two or three, and at 5 thereafter. That last count is for distinguishing a clean cover from a deletion; identifying the deletion can fail with fewer.

## Proof

The phase pairs (period, residue) for primes 3,5,7,13,19,37,73 are (2,0),(4,1),(3,1),(12,11),(18,15),(36,27),(9,3). Direct doubling checks them. The raw word is the complement of the OR of the remaining incidence rows, not their XOR. Every guard has a private address, so h is injective on the 128 named deletion sets.

For d=1, equality of observations means raw words differ by a constant. For d=2,3, it means a period-two word. For d≥4 it means a period-four word. Indeed X^36−1=(X^9−1)^4 in characteristic two, and X+1 occurs precisely once in X^9−1. Coprime factors other than X+1 see an invertible shift-plus-identity. Enumerating pairs of raw masks and retaining the resulting nonzero difference on residues 0,1,2,3 yields the following phase supports:
- d=1: {0,1,2,3}.
- d=2,3: {0,2}, {1,3}, {0,1,2,3}.
- d≥4: {1}, {0,2}, {0,1,2}, {3}, {1,3}, {0,2,3}, {0,1,2,3}.

The three inclusion-minimal conflicting supports at depth ≥4 are thus the disjoint resources {1}, {3} and {0,2}. If a bank spends k_i reads on phase i, separation under e errors and s erasures is precisely minimum Hamming separation at least b within every observation fiber. Necessity: erase up to s of the distinguishing coordinates, then split the remaining discrepancies between two error patterns of size at most e if their total is at most 2e. Sufficiency: outside erased coordinates a jointly consistent read could differ in at most 2e places. Every phase has nine physical sites. The minimal conflicting supports at d=1 and d=2,3 give the other two budgets in exactly the same way. The budgets are for physical cell queries, not arbitrary pooled or nonlinear observations.

## Standalone replay (JavaScript)

```js
const primes=[3,5,7,13,19,37,73], k=78557, N=36;
const rules=primes.map(p=>{
 let d=0,z=1,a=-1;
 do {if((k*z+1)%p===0)a=d; z=2*z%p; ++d;} while(z!==1);
 if(a<0 || N%d) throw Error("bad period");
 return [d,a];
});
const cover=Array.from({length:N},(_,n)=>
 rules.reduce((c,[d,a],i)=>c|((n%d===a?1:0)<<i),0));
if(cover.some(x=>!x))throw Error("hole in control");
const holes=Array.from({length:128},(_,j)=>cover.reduce((h,c,n)=>
 h|((c&j)===c?1n<<BigInt(n):0n),0n));
if(new Set(holes).size!==128)throw Error("private site");
const pop=j=>j.toString(2).replace(/0/g,"").length;
const full=(1n<<36n)-1n,D=h=>h^(((h<<1n)|(h>>35n))&full);
let obs=[...holes];
for(let d=1;d<=4;d++){
 obs=obs.map(D);
 const diffs=new Set();
 for(let i=0;i<128;i++) for(let j=0;j<i;j++)
   if(obs[i]===obs[j])diffs.add(Number((holes[i]^holes[j])&15n));
 console.log(d,new Set(obs).size,[...diffs].sort((a,b)=>a-b),
   Math.min(...obs.flatMap((v,i)=>v===0n&&i?[pop(i)]:[])));
}
```

## What transfers

[Xuda Ye, *Linear Expected Time for Graph Isomorphism under Independent Edge Sampling*, §7, Lemma 7.2](https://xuda-ye-math.github.io/Graph-Linear/Paper/main.pdf) makes residual degree-parity constraints solvable by fixing a tree of reserved fair edges. Leaf elimination gives a unique completion, hence no unintended bias between auxiliary rows. The exact common abstraction is to identify the kernel before placing supplemental reads. Here it comes from a repeated polynomial root, and the feasible subset of that kernel, not just its dimension, determines the answer. Ye's random-edge and running-time conclusions do not transfer.

[The Angry Bird, §§4–7](https://hexagonmath.org/pdf/2612.03566v1) keeps marked vertex weights through a planar state sum, checks local relations, then separately shows the path-algebra maps are isomorphisms. Analogously, a Pascal shadow is not assumed to be faithful: the explicit five-way zero fiber forces three added reads. This is a binary finite cover result, not a construction of a trivalent category. Likewise the [Bimonster preprint §2](https://hexagonmath.org/pdf/2612.02866v1) explicitly keeps marked normal isotropy during descent, but its geometric comparison cannot be replaced with binary rank.
