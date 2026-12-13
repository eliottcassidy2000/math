# Fixed wheels cannot erase two spare ranks; sparse masks pay the full prime-pair price

The 64-row repair minimum remains 224. Here the price counts **literal unordered repair pairs**, not distinct sums or (XOR, sum) records. The exact-rank frontier for arbitrary extra dimensions remains open. This note proves two obstructions covering different ways of trying to pad.

## 1. The fixed-prime certificate has an exact half-space limit

On q=2^n rows write d for an odd XOR difference of zero-based addresses. With one endpoint chosen canonically to have zeros on the support of d, the sum of positive labels is

    d+2+2a,     a ranges through the submasks of the complement of d.

Each value occurs on precisely 2^(wt(d)−1) unordered repair pairs: choose the orientations of the set bits modulo swapping the two endpoints.

Fix a low-coordinate subspace S containing an odd word, supported in the lowest h positions. Let K contain S with dim(K/S)=s. A fixed wheel is a set of odd primes with product Q, independent of width; a coset of S is called covered if every sum on every odd word in the coset is divisible by some wheel prime. Divisibility is a necessary condition for a certificate by this wheel, whether or not the factor is proper. Let L=n−h and t=Q−φ(Q). When L>3(t−1), **at most 2^(s−1) of the 2^s−1 added cosets can be covered.** This bound is sharp for a suitable fixed wheel on an infinite subsequence, with no extra prefix word.

For the arithmetic step, each free digit adds a unit residue step modulo Q. Starting from any nonempty set of residues A, adjoining A+u for a unit u increases its size unless A is already the whole residue ring: invariance by u would imply invariance by all residues. After m free digits the support therefore has size at least min(Q,m+1). If m≥t, some sum is a unit modulo Q, since there are only t nonunits. Indeed reserve t digits; fixing the others arbitrarily leaves at least one wheel survivor in each resulting fiber.

For the linear step, high bits are well-defined on quotient cosets because S is low. Any coset whose high word has at least L/3 zero bits cannot be covered. The other cosets are sum-free in K/S: two words with fewer than L/3 zeros agree in more than L/3 positions, so their XOR has more than L/3 zeros. A sum-free set B in F₂^s has size at most 2^(s−1) by comparing B to its translate by an element of B. This includes the case where the high-coordinate map has a kernel.

There is also a density statement. For a fixed wheel and m free digits, each residue is asymptotically uniform with Fourier error O(cos(π/Q)^m). Indeed a nontrivial character read of a single free bit has absolute value |(1+e^(2πi r·2^j/Q))/2|≤cos(π/Q). Thus on at least 2^(s−1)−1 added cosets, every odd mask has fraction φ(Q)/Q+o(1) of its literal pairs surviving trial division. Survivors are not asserted prime.

To achieve the upper limit on covered cosets, add s−1 fixed even singleton directions above S, leaving a zero separator bit, and then one all-ones tail above all those fixed directions. All 2^(s−1) tail cosets have sums 2^n+C in a fixed finite offset bank. Choose one divisor of each sum at a seed exponent and preserve all of them by a common order congruence, as in the [one-spare-rank construction](https://github.com/eliottcassidy2000/math/commit/95dd3ac154d3d52591244bb3d93f2dda15b1545f). The preserved factors are proper at large widths. No new difference is a prefix, by the separator. The other added cosets have fixed words and asymptotic wheel-survival fraction φ(Q)/Q. In particular at least two spare ranks cannot both be certified for free by any fixed bank of primes; this does not exclude growing banks or another compositeness proof.

## 2. Sparse difference words cost one unit, even with many runs

**Theorem.** Uniformly along any sequence of odd masks with wt(d)=o(n), their literal prime-pair count is (1+o(1))q/log q. There is no bounded-run assumption. In particular two padding masks each missing o(n) high bits cannot both be free even to first order: their XOR, plus any fixed odd word from S, is sparse and costs one full unit. This strengthens [Shannon's bounded-run obstruction](https://github.com/eliottcassidy2000/math/commit/c8eff749afd7e45a0634eec8febc078e67b57c8f). It does not rule out two substantially less dense extra directions.

Set c=(d+1)/2. Rather than freezing all potential carry sites to zero in the single cube, partition the image of a↦a+c into disjoint binary cubes as follows. Expose every input-free position where the constant c has bit one; positions where a is fixed are already known. On the remaining stretches a is entirely free and c has only zeros. A stretch that receives carry zero needs no exposures, and every output bit in it remains free. A stretch that receives carry one exposes its first bits until the first zero or until it ends. Past that zero the carry vanishes, and the rest remains free. The carry entering each stretch is determined by already exposed bits; all nonexposed choices vary independently within each leaf. Addition by c is injective, so these output cylinders are disjoint. Also a+c≤q−1, so no output is outside the n-bit board.

If w=wt(d), then wt(c)≤w+1, and the positions outside the free-zero stretches number at most 2w+1. Each exposed run is dominated by an independent geometric(1/2) cost, counting the first zero, with conditional exponential moment at parameter log(4/3) at most 2. This conditional bound suffices: at most 2w+2 stretches give a moment at most 2^(2w+2). Put K=ceil(sqrt(n(w+1))). Since w=o(n), outside an exponentially small fraction exp(−Ω(K)) of the input assignments, the final output cube fixes at most 2w+1+K=o(n) positions other than the required odd low bit of the label sum 2(a+c)+1. The bound holds also when a stretch ends without seeing a zero.

On each good cube, [Bourgain's prescribed-digit theorem](https://arxiv.org/abs/1307.0398) gives prime fraction (2+o(1))/log(2q), uniformly over positions and specified values. Sum over the good cubes. Even allowing *every* bad assignment to be prime adds at most an exponentially small fraction, hence an error o(1/log q) relative to the total number of distinct sums. There are 2^(n−w) distinct sums, each with multiplicity 2^(w−1). The product gives the claimed full coefficient. Both tails of the asymptotic use the partition, not just the existence of one carry-free cube.

An exhaustive finite partition check over all odd masks through ten bits enumerated 1,023 masks, 4,059 leaves and 29,524 distinct (mask, sum) records, confirming exact disjoint coverage. This checks the carry partition only; the prime asymptotic uses Bourgain.

```js
let cases=0, leaves=0, points=0;
const bits=(x,j)=>(x>>j)&1;
for(let n=1;n<=10;n++) for(let d=1;d<(1<<n);d+=2){
 const c=(d+1)>>1, force=d|c, target=new Set(), cover=new Set();
 for(let a=0;a<1<<n;a++)if(!(a&d))target.add(a+c);
 function go(j,carry,fixed,out){
  if(j===n){if(carry)throw Error('overflow');leaves++;const m=((1<<n)-1)^fixed;
   for(let sub=m;;sub=(sub-1)&m){let y=out|sub;if(cover.has(y)||!target.has(y))throw Error('overlap or bad');cover.add(y);points++;if(!sub)break;}return;}
  if(!(force>>j&1)&&!carry){go(j+1,0,fixed,out);return;}
  for(let a=0;a<=+( !(d>>j&1));a++){
   const v=a+bits(c,j)+carry;
   go(j+1,v>>1,fixed|1<<j,out|(v&1)<<j);
  }
 }
 go(0,0,0,0);if(cover.size!==target.size)throw Error('hole');cases++;
}
console.log({cases,leaves,points});
```
