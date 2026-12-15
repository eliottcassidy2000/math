# Prime-power tents with composite collars for density-one prime roots

This extends the [marked prime-power tuple transfer](https://github.com/eliottcassidy2000/math/blob/7c174734eedd638ac733aa2c9b353b892982a02b/research/gilbreath_prime_power_scales_marked_prime_tuple_transfer_20261215.md): its unrestricted power ray can already keep fixed composite collars, but that construction makes the root divisible by the guard primes and cannot be used for prime roots.

Fix a nonnegative half-gap profile z of length n and positive sum, a power degree d≥2, and a compatible chart of the root t, translation m, and entrance a modulo the squarefree wheel W (all primes ≤n+1). Let B_i be the partial sums, including B_0=0. Write the target labels L_i=a+2i m+2B_i t^d. “Compatible” means the root residue and every target label in the chart are units at W. For every **fixed finite list of nonzero offsets at each target label**, and every fixed ε>0, **a relative-density-one set of prime roots in the original progression** supports simultaneous target primes with all those displaced labels composite and span ≤(2B_n+ε)t^d. There is no change of the root progression in the conclusion. Consequently one may require a radius R(t)→∞ and a relative excess ε(t)→0 simultaneously for density-one prime roots, with no rate asserted.

## Guard a displaced label without making the root composite

For each requested displacement h at label i, choose a distinct guard prime q>n+1 with q∤h, outside W. Fix temporarily *any* unit residue u of the root modulo this q. Force

    a ≡ −h−2i m−2B_i u^d (mod q).

At the i-th target this leaves L_i≡−h, a unit. Each other target L_j has coefficient 2(j−i) of m, nonzero mod q since q>n+1. It forbids exactly one m residue at most. Choose m outside these at most n exclusions; there are at least q−n choices. Then all target labels survive, but L_i+h is divisible by q. Crucially this works for **every** unit u, not only one favorable class.

Let Q=W times all guard primes. Partition the original root progression by the finitely many compatible unit classes modulo Q; roots equal to guard primes are a finite exception. For each such class r choose a* and b by CRT, combining the local choices for a,m with the original marked chart. Each root class gets its own auxiliary labels, but the resulting claim is the union over *all* its classes.

## Transfer to primes

In a fixed class use t=r+Vx and m=b+Qx^d, where V is a large positive multiple of Q and representatives are nonnegative. The ratio 2nm/t^d approaches 2nQ/V^d, so select V for the requested ε. The coefficient of x^d in L_i−a is 2iQ+2B_i V^d, strictly increasing in i. Use J=max_(p|Q)(p−1) additional forms a+G_j(x), as in the original transfer. At each p|Q their constant offsets cover all residues except −a*; at each p≤k+J with p∤Q (k=n+1), set them all zero mod p. Choose distinct positive leading coefficients divisible by the product of primes up to k+J and not equal to any target coefficient. The unshifted target L_0=a ensures these auxiliary offsets do not add a forbidden class at p∤Q; since W contains all primes ≤k, the k targets alone leave a class at such p. At p>k+J the number of forms already gives admissibility. Thus every x has a positive local factor at every prime, with a uniform positive singular-series lower bound (use the k+J bound at primes larger than k+J).

Apply the **first** prime estimate in [Matthiesen–Teräväinen–Wang, Theorem 1.3(2)](https://arxiv.org/html/2405.12190#Thmtheorem1.3), for fixed polynomials and pairwise differences of degree d. The version's extra all-polynomials-degree-d requirement concerns the other direction of the estimate, not this one. For all but O_A(N/(log N)^A) x in a fixed dyadic range, the weighted count of anchors a≤N^d is ≫N^d. Discard anchors below a fixed bound (so guards imply genuine compositeness and divisibility of a prime by a small modulus cannot escape the entrance constraint) and proper prime powers in the forms, whose total weight is O(N^(d/2)(log N)^(k+J)). Positive weighted mass remains. On prime roots, the exceptional count is o(N/log N) by taking A>1 and using the prime number theorem for fixed arithmetic progressions. The auxiliary labels force a≡a* mod Q, so all the designated shifts are composite.

Using V rather than Q further subdivides into finitely many classes r' mod V; repeat for *every* unit lift r' of the original r mod Q, with the same CRT choices for a*,b. Finite unions plus dyadic summation restore relative density one in the original progression. This also works for prescribing a finite list of label-displacement pairs rather than a symmetric collar.

For the diagonal version, apply the fixed assertion for radius j and ε=1/j. Pick increasing thresholds X_j so that at every larger cutoff the relative failure for this fixed pair is at most 2^{-j}. On [X_j,X_{j+1}), use its j-th assertion. The union of failures has relative density zero: at any cutoff X, failures in the finitely many low-index bands are bounded, and the tail is bounded by the sum of 2^{-j} times the number of prime roots up to X. This gives R(t)→∞ and ε(t)→0, **not** a prescribed collar radius, a bound for gaps between labels, or consecutive prime tuples.

## Local replay

For word 87 of the mod-five tent, the one-guard local step at q=17 handles every unit square root class, all 14 labels, and both offsets ±2. The code checks 448 cases; at least five translations survive in each. In the proof different requested targets use distinct primes: the replay checks one guard at a time and does not assert a single q guards all 448 requests simultaneously.

```js
const result=(()=>{
const z=[0,0,1,3,6,2,7,2,6,3,1,0,0],B=[0];for(const h of z)B.push(B.at(-1)+h);
const q=17,d=2;
const M=x=>(x%q+q)%q;
let cases=0,minGood=q;
for(let u=1;u<q;u++)for(let i=0;i<B.length;i++)for(const h of [-2,2]){
 let good=0;for(let b=0;b<q;b++){
  const a=M(-h-2*i*b-2*B[i]*u**d);
  if(!B.every((v,j)=>M(a+2*j*b+2*v*u**d)!==0))continue;
  if(M(a+2*i*b+2*B[i]*u**d+h)!==0)throw Error("unguarded");
  good++;
 }if(good<q-(B.length-1))throw Error("local bound");
 cases++;minGood=Math.min(minGood,good);
}
return {cases,minGood};
})();
if(result.cases!==448||result.minGood!==5)throw Error("guard census");
console.log(result);
```

## Archive transfers

- [Constant-residue lowness lemma](https://github.com/eliottcassidy2000/math/commit/b1b20f14bba13f3d3f6e4960e083eb8a5fc22429): fix the local address while changing an independent parameter. Here the root residue is fixed temporarily while the translation moves.
- [Integer portraits in the Cayley framework](https://github.com/eliottcassidy2000/math/commit/015a11d7243863eb482628c21c15136a00dc56c6): keep a label's address separate from its motion. The target label and the marked displaced slot have distinct goals at each guard.
- [Four-loop affine prediction in doubly regular tournaments](https://github.com/eliottcassidy2000/math/commit/98cbf5a2332f61605169b18f15338aef9edbff57): an affine dependence is exploitable only if its slope survives the projection. Here 2(j−i) is a unit, so exactly one translation is excluded per other label; no tournament claim is imported.
