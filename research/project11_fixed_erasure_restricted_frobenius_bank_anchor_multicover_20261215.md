# Fixed-erasure restricted Frobenius banks: anchors, multicover, and a sharp size bound

The [two- versus three-prime restricted-bank result](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md) leaves open what happens when the erasure budget is fixed and the number of distinct prime factors is allowed to grow. The answer differs between a **binary list** of available fields/exponents (the factorization of the extension degree is supplied) and a **dense availability mask** of length equal to the extension degree.

Fix h=f+1, where f is the number of allowed erasures. Let ℓ≥1 be the number of distinct prime divisors of extension degree d≥2; let E be the available list of n distinct exponents modulo d, with nonnegative costs. For rank two and universal recovery the exact constraint on a selected bank is: for each prime ℓ_i|d and each residue a, at least h selected exponents lie *outside* class a modulo ℓ_i. This is equivalent to the cited class cap, and enforces a nonempty surviving bank of at least two distinct phases after f erasures.

## Anchor reduction: exact algorithm at a fixed erasure budget

Enumerate h selected anchor labels. For each prime partition, a residue class that contains no anchor already has h selected labels outside it. Otherwise if c anchors lie in a class, exactly c further outside labels must be bought. The residual problem is a weighted 0–1 multicover, with one coordinate for each anchor-occupied class, demand c, and candidate contribution 1 to that coordinate exactly when its residue lies outside the class. Use capped-count dynamic programming in those coordinates. The sum of demands is exactly hℓ, so its state product is at most 2^(hℓ) by c+1≤2^c. Including all anchors and scanning the remaining n candidates for each gives time
```
binom(n,h) · n · 2^(hℓ) · poly(ℓh, bit size).
```
An optimal bank contains h anchors, so minimization is exact. For f=0 each single anchor leaves ordinary set cover on the prime labels. For fixed f this is polynomial in dense-mask size because 2^ℓ≤d, and polynomial for fixed ℓ even on a binary list. It does not contradict three-prime hardness with f as part of the input.

## Sharp size of an inclusion-minimal bank

Every inclusion-minimal bank has at most h·max(2,ℓ) labels, and this is sharp. For a bank of k>2h, each prime partition has at most one tight class of size k−h>k/2. A label is indispensable iff it lies outside some tight class. Their complements each have size h and must cover the bank, giving k≤hℓ. This proves that one can choose a minimum-cost bank within the bound, even with zero prices.

For ℓ≥2, make ℓ groups of h available labels, with group i having residue 1 at prime i and residue 0 at every other prime. Each occupied class has at least h selected labels outside it; deleting any one label leaves a class with only h−1 outside. Distinct lifts modulo a sufficiently high power of one of the primes implement repeated residue vectors without repeating a physical exponent. For ℓ=1 use two distinct residue classes with h labels each.

## NP-completeness for every fixed f in binary list size, even unit costs

Reduce [Set Cover (Karp 1972)](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf) with nonempty universe. Assign a distinct prime to each ground element and two more primes to guards I and II. Each set label has bit 1 in an element partition iff it contains that element. In both guards, all set labels have bits (1,0).

Introduce h anchor labels, all with element bits 0 and guard-I bit 0; exactly one anchor has guard-II bit 1 and the others have bit 0. Introduce h−1 sentinel labels with element bits 1 and guard bits (1,1). CRT realizes all vectors; distinguish repeated vectors by lifting modulo a high enough power of one prime. The binary modulus, factorization, list and all unit costs have polynomial length. As in the two- versus three-prime result one can generate the requisite polynomially bounded primes with trial division.

Guard I forces *all* h anchors (outside its bit-1 class). Guard II forces all h−1 sentinels as well as the already required distinguished anchor (outside its bit-0 class). In each element partition, the anchors satisfy the outside demand for bit 1; the sentinels supply exactly h−1 outsiders to bit 0. One more outside label for bit 0 is required, meaning an actual set containing that element. Conversely a set cover of a nonempty universe includes at least one set. Then guard I has at least h selected labels of bit 1, guard II has at least h selected labels of bit 0, and every element requirement holds. Residues other than 0,1 impose no extra restriction. Thus the optimum is exactly 2h−1 plus the set-cover optimum. Feasibility at a given cost is in NP by counting residues. This holds also at f=0; hardness here does not extend to dense-mask inputs with f fixed, to rank three, or to the source's actual availability masks without a separate proof.

## Checks and project interface

The replay checks 720 weighted masks for 1–4 partitions and h=1–3 against brute force and 30 sharp inclusion-minimal configurations. It works with the residue vectors, not finite-field enumeration. The [Witt cap calculation](https://github.com/eliottcassidy2000/math/blob/db0ae929c069f8bfc109b63145ede6ed01d69550/research/project11_witt_collision_bucket_exact_axis_caps_and_jet_rank_20261215.md) restricts which coefficients can be read before Frobenius copies are even bought. These are different constraints; the exact rank-two acquisition algorithm takes availability as supplied and does not turn a discarded coefficient into an erasure. It gives no PH separation, and it is not a factoring algorithm.

```js

function bank(S,l,h) {
 for(let k=0;k<l;k++){
  const cnt=new Map();
  for(const x of S)cnt.set(x.r[k],1+(cnt.get(x.r[k])??0));
  if(S.length-Math.max(0,...cnt.values())<h)return false;
 } return true;
}
function anchor(A,E,l,h) {
 const qs=[];
 for(let k=0;k<l;k++){
  const row=new Map();
  for(const x of A)row.set(x.r[k],1+(row.get(x.r[k])??0));
  for(const [a,f] of row)qs.push([k,a,f]);
 }
 let dp=new Map([[qs.map(()=>0).join(","),A.reduce((s,x)=>s+x.c,0)]]);
 for(const x of E.filter(x=>!A.includes(x))){
   const next=new Map(dp);
   for(const [key,v] of dp){
     const state=key.split(",").map(Number).map((m,i)=>Math.min(qs[i][2],m+Number(x.r[qs[i][0]]!==qs[i][1])));
     const z=state.join(",");next.set(z,Math.min(next.get(z)??Infinity,v+x.c));
   }
   dp=next;
 }
 return dp.get(qs.map(x=>x[2]).join(","))??Infinity;
}
let checked=0,tight=0;
let seed=41;function draw(q){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%q;}
for(let l=1;l<=4;l++)for(let h=1;h<=3;h++)for(let t=0;t<60;t++){
 const n=4+draw(4), E=Array.from({length:n},()=>({r:Array.from({length:l},()=>draw(3)),c:draw(7)}));
 let opt=Infinity, dp=Infinity;
 for(let S=1;S<(1<<n);S++){
  const B=E.filter((_,i)=>S>>i&1);
  if(B.length===h)dp=Math.min(dp,anchor(B,E,l,h));
  if(!bank(B,l,h))continue;
  opt=Math.min(opt,B.reduce((s,x)=>s+x.c,0));
  if(B.every(x=>!bank(B.filter(y=>y!==x),l,h))&& B.length>h*Math.max(2,l))throw Error("size");
 }
 if(opt!==dp)throw Error("DP");
 checked++;
}
for(let l=2;l<=7;l++)for(let h=1;h<=5;h++){
 const E=Array.from({length:l*h},(_,i)=>({r:Array.from({length:l},(_,k)=>Number(k===Math.floor(i/h))),c:1}));
 if(!bank(E,l,h)||E.some(x=>bank(E.filter(y=>y!==x),l,h)))throw Error("tight");
 tight++;
}
console.log({checked,tight});

```

## Extension to a specified witness: successful-pair graph

The [two-copy heavy-line test](https://github.com/eliottcassidy2000/math/blob/635c2136ac695a03946d71690f463a5c416d8292/research/project11-two-copy-stride-heavy-line-census.md) marks, on one fixed rank-r coefficient packet, exactly which pairs already recover a nonzero base-field direction. Make the graph of these pairs on the available exponents. A bank always retains a successful pair after f erasures iff the graph induced on the bank has vertex cover number at least h=f+1. This is an **exact test for pair-certified recovery**, not a necessary condition for arbitrary many-copy descent. If this test is feasible at all, some inclusion-minimal feasible bank has at most 2h labels. To see it, in a minimal bank the cover number is exactly h and drops by one on deleting any vertex. Thus every vertex is omitted by some maximum independent set, so the intersection of all maximum independent sets is empty. For any collection of maximum independent sets, with union U and intersection I, one has |U|+|I|≥2α: adding a new maximum set S gains |S\U| union vertices and loses |I\S| intersection vertices; (S∩U)∪(I\S) is independent and has size at most α, implying the gain is at least the loss. Applying this to all maximum independent sets gives n≥2α, equivalently n≤2h for the minimal bank. A matching of h disjoint pairs realizes the bound for general graphs. This does not assert that every graph (or a tight matching of arbitrary size) arises from the heavy-line geometry.

In the universal rank-two problem one needs a separate graph per prime, and every graph must retain an edge. Each is complete multipartite by the exponent residues, so its cover number is the class-cap formula. Replacing those graphs with the graph of the *union* of their edges is not valid: the degree-30 even-parity example has every pair good in some prime partitions but no pair good in all of them.
