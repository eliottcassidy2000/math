# Variable-length certificates lower the negative-tree rate to 13/6

The [15-step uniform block](https://github.com/eliottcassidy2000/math/blob/7bb55ea9d58ef64f0fd213fac562e9ff812b62e9/research/collatz-negative-shadow-15-block-uniform-upper-bound.md) has rate 7/3; the [shorter-lookahead controller](https://github.com/eliottcassidy2000/math/blob/319efc1dc28f50459821aafee13b7a9a67430e67/research/fermat-collatz-negative-tree-263-over-120-unit-policy.md) achieves 83/38. Here we allow up to **23 known ternary digits** and a variable stopping mark. This is a different lookahead regime, not an improvement at the shorter controller's information budget.

**Exact certificate.** From every positive ternary unit x there is a path of 1≤h≤22 odd inversions, leaving a ternary unit y. Let E be the total number of shortcuts used. With φ(x)=0 on 1 mod 3 and φ(x)=10 on 2 mod 3, the path satisfies

    6E−13h + φ(y) ≤ φ(x).

This is sufficient to concatenate blocks from every unit, including 2, and then truncate the final block to any prescribed odd depth h. All intermediate children are units. The overshoot is at most 21 odds and the potentials telescope, so

    L(h) ≤ (13h+283)/6.

In the [exact-reserve first-spill formula](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md) the terminal gate adds at most one even slot. For each fixed ternary valuation, the coefficient in the constructed odd-depth upper bound therefore drops to

    2 + (4/3)/log₂(3/2) = 4.279348388… .

The gap to the lower bound at the fixed root remains; this proves neither an online 13/6 policy with fewer known digits nor a rate lower bound.

## Exact finite check with sparse refinement

In magnitudes an inversion of cost a maps x to (2^a x+1)/3. Allow a in {1,3,5,7,9} for x=1 mod 3 and {2,4,6,8,10} for x=2 mod3. Discard nonunit children. The best nonempty margin with at most h odd moves is

    G_h(x) = min over allowed a [6a−13 + min(φ(y), G_(h−1)(y))].

The inner min is the first-hit decision: stop or continue, instead of demanding that every certificate use the same number of odd inversions. As the child reduces precision by one digit, G_h depends only on x mod 3^(h+1). Once a class has a certificate, every lift keeps it: no need to revisit those residues. The dense array below handles fourteen layers; above that it lifts only the residue classes not yet proved, and uses memoized local evaluation for their children. The number of uncovered classes at h=14,…,22 is exactly

    21442,24612,27578,29052,1455,104,13,2,0.

These are counts of actual modular classes, not their densities. The two classes left at layer 21 force one further look in this particular certificate, not a general optimality claim.

```js
const D=14,H=22,I=5000,M=Array.from({length:H+2},(_,i)=>3**i);
function phi(x){return x%3===1?0:10;}
function compose(x,n,prev){
 let a=x%3===1?1:2,z=x*(2**a)%n,b=I;const m=n/3;
 for(let j=0;j<5;j++,a+=2){
  let y=(z+1)/3;if(y===m)y=0;
  if(y%3)b=Math.min(b,6*a-13+Math.min(phi(y),prev(y)));
  z=4*z%n;
 }
 return b;
}
let f=new Int16Array(3).fill(I);
for(let h=1;h<=D;h++){
 const g=new Int16Array(M[h+1]).fill(I);
 for(let x=1;x<g.length;x++)if(x%3)g[x]=compose(x,g.length,y=>f[y]);
 f=g;
}
let bad=[];
for(let x=1;x<f.length;x++)if(x%3&&f[x]>phi(x))bad.push(x);
const census=[bad.length], memo=Array.from({length:H+1},()=>new Map());
function G(h,x){
 if(h===D)return f[x];
 const a=memo[h];if(a.has(x))return a.get(x);
 const b=compose(x,M[h+1],y=>G(h-1,y));a.set(x,b);return b;
}
for(let h=D+1;h<=H;h++){
 const next=[];
 for(const x of bad)for(let j=0;j<3;j++){
  const z=x+j*M[h];if(G(h,z)>phi(z))next.push(z);
 }
 bad=next;census.push(bad.length);
 for(let k=D+1;k<=h;k++)memo[k].clear();
}
if(census.join()!=="21442,24612,27578,29052,1455,104,13,2,0")throw Error("cover");
```

All integer arithmetic is exact in JavaScript Number: the largest modulus is 3^23 and the recurrence only multiplies a residue by four. The costs fit the signed 16-bit reference arrays. The residue code is used for a proof of a finite covering; actual compositions apply to the *same* positive integer lift.

Archive draws: the [frieze reset-state experiment](https://github.com/eliottcassidy2000/math/blob/b564c07605ba660981d27e7db14439765ef89c6b/04-computation/experiments/frieze_collatz_reset2_20261007.py) suggests separating first return from nominal period; the [scaled Steinhaus self-similar tail](https://github.com/eliottcassidy2000/math/blob/b564c07605ba660981d27e7db14439765ef89c6b/07-reflections/the-huge-tail-is-the-construction-scaled-steinhaus-self-similarity.md) suggests refining only unresolved cells; the [odd-prime square-sum contact window](https://github.com/eliottcassidy2000/math/blob/b564c07605ba660981d27e7db14439765ef89c6b/05-knowledge/results/rh_24_25_archive_context_map_20261209.md) separates exact boundary repairs from an average number of contacts.
