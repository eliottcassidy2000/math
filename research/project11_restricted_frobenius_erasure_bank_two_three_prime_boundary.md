# The two-to-three-prime boundary for restricted Frobenius acquisition

The [trace-dual computation for Project 11](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2e8f270e359b00b6418aec5503da38adbe1775ff/notes/project11-frobenius-erasure-trace-dual-rank.md) gives an optimal consecutive bank when all exponents are available. Here the availability mask can come from a return reader or an acquisition constraint. The new result: **restricted rank-two bank selection is weighted bipartite flow for two prime factors of the extension degree, but NP-complete for three**, already with unit prices.

## Exact condition (one fixed extension, universal over the rank-two witness)

Let L=F_(p^d), and suppose a list E of distinct exponents modulo d is available, with nonnegative selection prices. The factorization of d is supplied. Want n selected exponents surviving any f known erasures, for every two-dimensional prime-field coefficient space, where n≥f+2. For a basis b,c of such a space, row normalization gives (1,(c/b)^(p^i)). Two rows agree iff their labels agree modulo the degree of c/b over F_p. Every prime divisor of d can be this degree, and degrees >1 refine at least one prime residue partition. So if c_l(a) denotes the number selected at residue a modulo l, the exact simultaneous condition is
```
c_l(a) ≤ n−f−1  for every prime l | d and every a mod l.
```
If a class exceeds this cap, erase all labels outside it. Conversely, no surviving set of n−f rows can lie in one class. Thus checking a *specified* bank is easy; the complexity concerns choosing it from a restricted list.

## Two distinct prime divisors

For d with distinct prime divisors l,m only, make a bipartite multigraph of the used residues modulo l and modulo m. Each available exponent is a unit-capacity edge with its price. Allow each vertex capacity c=n−f−1. A minimum-cost integral flow of value n is exactly the cheapest feasible bank: use source-to-left and right-to-sink arcs of capacity c. Parallel edges handle higher powers in d without merging physical exponents. With one prime use disjoint bins instead. The minimum over admissible n can be found by enumerating n≤|E|. No factoring oracle is needed when the factors are supplied.

## Three distinct prime divisors

Use [Karp's three-dimensional matching](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf#page=15). For three parts of size n≥2 choose three distinct primes l,m,q larger than the part sizes and use d=lmq. Assign distinct residues to the vertices in each part. Encode each allowed triple by its CRT exponent and make only those exponents available at unit price. Set f=n−2, so the cap is one. A bank of n copies exists iff there is a perfect matching. With nonnegative unit cost, asking for a bank of at most n is equivalent, since survival requires at least f+2=n. The primes may be found by scanning a polynomial-sized interval using trial division, and d itself is polynomially bounded in the part size. Hence the result even holds if the available list is given as an explicit mask of length d. Certificate verification is just counting the selected residues. This does **not** claim hardness for three fixed primes, or for f fixed independently of input length.

A small archive transfer: the [even-parity cube rows](https://github.com/eliottcassidy2000/math/blob/aa26fb6c600ed4be2b35d772a74234e6b44be2a8/research/marked-row-compression-matroid-two-three-prime-boundary.md) now become exponents 0,16,21,25 in degree 30. Each pair of prime partitions admits a common two-copy bank, but every pair of these exponents repeats in one of the three partitions. Full rank universally needs three distinct exponents when no erasures are required; the choices made for separate partition pairs cannot simply be identified.

## Reading the analogy correctly

The row-compression archive contributed the CRT obstruction; [marked frieze certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/multiplication-wedge-frieze-certificates-and-alternating-blocks.md) distinguish verifying a certificate from acquiring one; the [mixed return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) distinguishes independent recovery from one compatible integer lift. This is an exact finite transfer at a single characteristic for universal rank-two recovery. It does not show that Project 11 supplies an NP-hard availability mask, prove anything about factoring or PH noncollapse, or construct a pivot shared across primes.

Replay checks 11,073 bounded erasure masks against the class-capacity test using the rank-two residue criterion.

```js
console.log((()=>{
function good(A,d){return [2,3,5].filter(p=>d%p===0).every(p=>A.some(a=>a%p!==A[0]%p));}
function crit(S,d,f){return [2,3,5].filter(p=>d%p===0).every(p=>{let c=Array(p).fill(0);for(const a of S)c[a%p]++;return Math.max(...c)<=S.length-f-1;});}
let checks=0;for(const d of [6,10,15,30]){let labels=Array.from({length:d},(_,i)=>i);
 for(let u=0;u<600;u++){labels=labels.slice(1).concat(labels[0]);[labels[u%d],labels[(7*u+3)%d]]=[labels[(7*u+3)%d],labels[u%d]];let n=u%Math.min(d,9)+1,S=labels.slice(0,n);for(let f=0;f<n;f++){let G=true;for(let mask=1;mask<1<<n;mask++){let A=S.filter((_,i)=>mask>>i&1);if(A.length===n-f&&!good(A,d)){G=false;break;}}if(G!==crit(S,d,f))throw Error("screen");checks++;}}
}
const cube=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]],A=cube.map(([a,b,c])=>Array.from({length:30},(_,i)=>i).find(i=>i%2===a&&i%3===b&&i%5===c));return {checks,degrees:[6,10,15,30],A};
})());
```
