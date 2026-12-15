# Arbitrarily many upward dyadic lifts can jointly hide a Gilbreath cap break

**Proved in a capped residue-and-guards model.** For every k≥1 and every even integer M>0, there is a supplied integer fold cone with exactly k independently variable coordinates. Each variable is either M/2 or 3M/2, with the same residue modulo M; all other coordinates are pinned and every input is at most 3M/2. The apex from all low choices is M, each proper subset of upward +M lifts leaves it exactly M, and the full set of k lifts makes it exactly 0. In particular all lower-order finite differences at the reference vanish. For dyadic M≥8, this is a (k)-way hidden cap breach, even with residue precision as large as desired.

[Nemenyi’s prime-sourced width-four fixture](https://github.com/eliottcassidy2000/math/blob/8a6ee67c18357de7cf7a47b64f2492aee9653314/research/nemenyi_gilbreath_first_cap_break_dyadic_three_way_mask.md) finds the first three-way event in a residue-only envelope on an actual cone. Here extra coordinates are explicitly fixed as guards; no claim of realizing these cones on consecutive primes, of having no guards, or of certifying a global cap.

## Extreme ancestry and the odd intermediate row

Work in units of M/2, so seed entries are 0,1,3. In any cone with heights ≤3, its apex is 3 only if its entire ancestral bottom row consists of 0 and 3. Indeed a 3 must have one 0 and one 3 as parents. Move one coordinate at a time across that preceding row: knowing one extreme parent and a neighboring difference 0 or 3 forces the next parent to be extreme. That preceding row contains a 3, so repeat downward. Conversely, if its bottom row is all 0 and 3, all folds stay in those two heights and its odd apex must be 3. This is the [extremal ancestry test](https://github.com/eliottcassidy2000/abstract-structures/commit/6cd6f6ebf234de03fc0343e97ecb13e57a6f72c4) applied to a new programmable phase.

Choose a power of two L with L−1≥k. Make two blocks of length L. In each block the final entry is 0 and the first L−1 entries are odd. The right block has all of its odd entries pinned to 3. In the left block any k odd entries independently take 1+2x_i, and the rest are pinned to 3.

At depth L−1 all entries are odd: every length-L window contains exactly one zero, and all Pascal coefficients at L−1 are odd. That row therefore consists of 1+2H_j. The top-ancestry test gives H_0=product_i x_i and H_L=1. After one further fold the row is exactly 2 times the binary differences of the H bits. Subsequent folds on a two-level row obey Pascal XOR. After L further folds, Lucas at the pure dyadic depth reads only H_0 and H_L, so the final apex in these units is
```
2 · (H_0 XOR H_L) = 2 (1 − product_i x_i).
```
Rescaling gives the stated formula. The late binary comparison is what complements the conjunction without making any input edit downward.

## Independent conjunction blocks

Use s+1 blocks of length L with the same zero-at-end parity pattern. In each block choose its own distinct free odd lifts and pin all remaining odd entries to 3. After the all-odd intermediate row, fold Ls more times. The final normalized apex is twice the XOR of the conjunction bits belonging exactly to blocks indexed by submasks of s: low address digits are zero, so no shifted block entrance contributes to the final read. Thus any XOR of disjoint positive monomials compiles by padding to a power-of-two number of blocks with identically cold blocks; pin an all-extreme guard block for a constant one. This is not a construction of arbitrary overlapping input reuse.

## Exact read consequences

At the all-low reference a **single exact variable coordinate** certifies the breach by establishing that not all lifts were taken. To decide this same threshold for *every* admissible completion, **k arbitrary binary XORs are necessary and sufficient**, fixed or adaptive in the worst case. Follow the unique all-upward, non-breaching input along a truthful tree: fewer than k queries leave a nonzero kernel of the linear response map on that path, and translating this input by it gives a breaching input on the same path. But one exact count of the lift bits also decides the predicate; it is not an XOR. This explains why bounded-order sensitivity tests, a positive witness, all-input sketches, and aggregate counts give different answers even with the same residues.

## Archive crosswalk

- [Catalan popcount tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-tree-popcount-exact-degree-barrier.md): a low-order observable can force an entire address palette. Here the Boolean degree is literal on one fixed cube; no Catalan maximum-degree theorem is transferred.
- [Quadratic Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md): the binomial support chooses which address blocks survive. Our degree-k clause is injected at the odd row first, not obtained from a quadratic rank argument.
- [Half-lattice programmable erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md): a nonlinear write followed by binary Pascal propagation. The present guards write independent conjunction blocks, not ordinary residue-wise erasures.

## Replay

11,754 direct integer fold checks: all lift assignments through k=10 at five dyadic moduli, and mixed block compilation examples.

~~~js
function fold(x,d){x=x.slice();for(let k=0;k<d;k++){for(let i=1;i<x.length;i++)x[i-1]=Math.abs(x[i]-x[i-1]);x.pop();}return x;}
function block(L,M,k,bits){
 const A=Array(L-1).fill(3*M/2);for(let i=0;i<k;i++)A[i]=M/2+M*((bits>>i)&1);return A.concat(0);
}
let cases=0;
for(const M of [2,4,8,16,32])for(let k=1;k<=10;k++){
 let L=2;while(L<=k)L*=2;
 for(let v=0;v<1<<k;v++){
  const w=block(L,M,k,v).concat(block(L,M,0,0));
  const mid=fold(w,L-1);if(mid.some(s=>s!==M/2&&s!==3*M/2))throw Error("odd phase");
  if(fold(w,2*L-1)[0]!==M*+(v!==(1<<k)-1))throw Error("masked breach");
  cases++;
 }
}
for(let L of [4,8,16])for(let s=1;s<=7;s++){
 const b=s+1,K=3;
 for(let mask=0;mask<1<<b;mask++){
  let seed=[],sum=0;
  for(let j=0;j<b;j++){
   let h=(mask>>j)&1;
   seed.push(...block(L,8,K,h?7:6));
   if((j&s)===j)sum^=h;
  }
  if(fold(seed,seed.length-1)[0]!==8*sum)throw Error("block compilation");
  cases++;
 }
}
console.log({cases});
~~~
