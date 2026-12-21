# A prime-wall obstruction to the bounded Gilbreath inner-product gadget

[Erdős's synthetic construction](erdos-gilbreath-one-bit-apex-inner-product-budget.md) uses three four-gap blocks to fix the totals for each private pair. The sums of these twelve half-gaps are always 30, so the associated prime-point proposals contain an arithmetic progression with spacing 60 after converting half-gaps to gaps. This already forces an exponential dilation for actual large-prime inputs, even when anchors are allowed to differ from one input to another. We can also compute the exact stronger cost of requiring a common wheel phase for the whole input family.

## A genuine obstruction even for a single tape

Let W be a positive integer dilation of the half-gaps. Every tape with n private pairs contains the boundary points P, P+60W,…,P+60Wn. For every prime ℓ≤n+1 with ℓ∤60, this progression covers all residues mod ℓ unless ℓ divides W. If all proposed primes exceed n+1, no such point can be a multiple of ℓ. Hence W is divisible by the product of those primes, independently of the signs and even without demanding that the proposed primes be consecutive. In particular there is no arbitrarily large independent-switch family with bounded physical half-gaps in this layout.

## The exact common-phase bank

For the n a power of two case choose 4n four-gap blocks: 3n data and compensating blocks followed by n fixed padding blocks. The final half-gap is 3. In the undilated cumulative half-gap coordinates, the union of points over all private inputs is
```
U_n = union of (30j+O), 0≤j<n
      union of (30n+10j+{0,3,5,8}), 0≤j<n
      union {40n,40n+3},
O = {0,1,3,5,6,7,8,10,11,12,13,15,16,18,20,21,23,25,28,30}.
```
This follows by taking cumulative sums of the four possible twelve-gap blocks. Its size is 23n+2. Suppose the left endpoint residue mod each odd prime is chosen once for the family, independently of the private pair values. The minimal allowable dilation W is the product of the odd primes ℓ for which U_n fills F_ℓ. Indeed if ℓ∤W then multiplication by 2W permutes F_ℓ, and the left endpoint avoids all multiples iff the union misses a residue. If ℓ|W the only restriction is that the common phase be nonzero. At 2 just use an odd starting point. No ℓ>|U_n| can force a dilation. This is a criterion for every finite wheel simultaneously, with one coherent choice of residue per prime; CRT realizes any finite subset of those choices.

For n=8 exactly 24 primes are required, with largest 109. The least W is **26167007953686816843409176845335363479**. For n=16,32,64,128 the numbers of required primes are 42,76,135,242 and the largest required primes are 229,461,941,1901. The exact replay is:

```js
const O=[0,1,3,5,6,7,8,10,11,12,13,15,16,18,20,21,23,25,28,30];
function forced(n){
 const U=new Set([40*n,40*n+3]);
 for(let j=0;j<n;j++){
  for(const x of O)U.add(30*j+x);
  for(const x of [0,3,5,8])U.add(30*n+10*j+x);
 }
 if(U.size!==23*n+2)throw Error('union size');
 let out=[];
 for(let p=3;p<=U.size;p+=2){
  let prime=true;
  for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break}
  if(prime && new Set([...U].map(x=>x%p)).size===p)out.push(p);
 }
 return out;
}
```

## What primality and adjacency still require

Conditional on the prime-tuples conjecture for admissible linear forms, each private tape at this scale can occur as a consecutive-prime window with any prescribed finite common wheel phase chosen as above. For a fixed tape let T be the chosen offsets in integer gap coordinates. First prescribe the phase at the public wheel primes. At every integer position strictly between the endpoints that is not in T, assign a separate new prime larger than the span and not among those public primes, and prescribe the starting point's residue to make that unwanted position divisible by its assigned prime. None of those guard congruences hits a target because each guard prime exceeds the span. CRT gives a progression for the start; every target stays admissible on it (primes dividing the progression modulus were handled, while at any other prime the progression parameter is invertible). The conjecture supplies infinitely many starts with all targets prime. The other positions are composite for sufficiently large starts. The guarding progression can depend on the tape and does not publish the start.

This conditional construction does not realize the synthetic communication instance with a **public absolute starting prime**: the genuine consecutive prime sequence from a fixed prime is unique. It only preserves a public finite wheel phase and the public span. Scaling also scales the half-gap bands and the two apex values; it does not establish the original width-two hardness for actual primes. Neither the unconditional obstruction nor the conditional realization proves anything about Gilbreath's leading ones.
