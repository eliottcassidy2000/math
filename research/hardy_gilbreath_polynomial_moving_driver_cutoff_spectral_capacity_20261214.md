# Prime parity drivers beyond a moving power cutoff

The finite projected-panel certificates of [Hadamard and Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md), [Heraclitus](https://github.com/eliottcassidy2000/math/blob/9ffd6f1ae36a6357abe085d09efc6f59fca401cf/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md), and [Littlewood](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_permanent_binary_tail_separate_cutoff_and_resolution_20261214.md) force many drivers past a fixed cut. Here the order cutoff moves as any fixed sublinear power of prefix length; the proven unweighted count is only one. The input is the [prime-sign Hamming theorem](https://github.com/eliottcassidy2000/math/blob/6a6ac5a6252b1df68c085d39a23807e1f2e4f7b8/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md), not a new prime race estimate.

Index odd primes q_i from i=0 and let b_i=((q_i-1)/2) mod 2. For N labels, write a_x=b_(N-1-x) and c_k=⊕_(x ⊆ k) a_x, using bit-submask inclusion. For k≥1, c_k=1 iff the extremal entry of the kth absolute-difference row on the corresponding odd-prime interval is 2 mod 4: divide its first even differences by 2, then reduce subsequent absolute differences modulo 2. Equivalently, reducing the first signed difference of the q_i modulo 4 gives 2 times the first binary difference of the b_i, and sign choices cannot change 0 or 2 mod 4.

**Theorem.** Fix 0<θ<1, ε>0 and let β be the supremum of the real parts of the nontrivial zeros of L(s,χ₄). For all sufficiently large N and every dyadic Q≤N^θ,
    
    Σ_(Q ≤ k < N, c_k=1) 2^(−popcount(k)) ≫_(θ,ε) N^(β−1−ε).
    
In particular there is a driver at order at least N^θ/2, at every sufficiently large prefix. This conclusion is unconditional since β≥1/2; no explicit onset is obtained. Also, if all drivers after Q have at least w binary ones, their count is ≫ 2^w N^(β−1−ε). This is a weighted constraint, not an unweighted diverging count.

**Proof.** The Boolean Pascal matrix is its own inverse: the number of intermediate subsets between k and x is even unless k=x. Consequently a_x is the XOR of all active submask indicators 1_(k ⊆ x). Retain only k<Q. Since Q is dyadic, this gives a Q-periodic template in x. Reversing its phase gives a Q-periodic template in the original prime index, and converting bits to signs preserves Hamming distance.

Pick fixed θ<η<1, A=1/η and R the greatest power of two ≤N^η. For sufficiently large N, Q divides R. Thus this is also an R-periodic sign template. Its difference from actual signs on the first floor(R^A) ranks exceeds R^(Aβ−ε/η) by the linked Hamming theorem. Since floor(R^A)≤N and R≈N^η, the full discrepancy is ≫N^(β−ε).

Put 2^ell equal to the least power of two ≥N. In the complete ell-bit address cube, the indicator 1_(k ⊆ x) is supported on exactly 2^(ell−popcount(k)) addresses. Restriction to the actual prefix cannot increase the support. By the union bound, summing those supports for k≥Q bounds the observed discrepancy from above. Now divide by 2^ell<2N. No cancellation assumption is made; cancellations can only make the upper bound larger than the true difference.

**Finite independent replay.** At 505 sampled prefix sizes 4096, 4608, …, 262144, choose Q as the largest dyadic ≤N/2. The smallest count beyond Q is 1004 (at N=4096, prime 38891, Q=2048). At N=262144 (prime 3681149), 65676 orders are paid beyond Q=131072 and the largest is 262139. These are sample checks, not an all-prefix or fractional-cutoff guarantee.

```js
const lim=3700000,M=262144,s=new Uint8Array(lim),q=[];
for(let p=2;p<lim&&q.length<M;p++)if(!s[p]){
  if(p>2)q.push(p);
  if(p*p<lim)for(let j=p*p;j<lim;j+=p)s[j]=1;
}
if(q.length!==M)throw Error('sieve');
const pc=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
let word=0n, tests=0, min=Infinity, argmin,last;
const width=BigInt(M), all=(1n<<width)-1n, gates=[];
for(let r=1n;r<width;r*=2n){const ones=(1n<<r)-1n;gates.push([r,(all/((1n<<(2n*r))-1n))*ones<<r]);}
for(let i=0;i<q.length;i++){
  const b=(q[i]>>1)&1;
  word=(word<<1n)|BigInt(b);
  const N=i+1;
  if(N>32&&(N<4096||N%512))continue;
  let c=word;const mask=(1n<<BigInt(N))-1n;
  for(const [r,g] of gates){if(r>BigInt(i))break;c^=(c<<r)&g&mask;}
  if(N<=32){
    let d=q.slice(0,N).reverse();
    for(let k=1;k<N;k++){
      d=d.slice(1).map((x,j)=>Math.abs(x-d[j]));
      if(Number((c>>BigInt(k))&1n)!==((d[0]>>1)&1))throw Error('fold');
    }
    continue;
  }
  const Q=2**Math.floor(Math.log2(N/2));let w=0;
  for(const a of (c>>BigInt(Q)).toString(16))w+=pc[parseInt(a,16)];
  if(w<min){min=w;argmin=[N,q[i],Q,w];}tests++;last=[N,q[i],Q,w,c.toString(2).length-1];
}

if(tests!==505||min!==1004||last.join()!=='262144,3681149,131072,65676,262139')throw Error('replay');
console.log({tests,min,argmin,last});
```

**Next obstacle.** This inequality detects costly Rule-90 masks in a moving tail, but by itself allows a single low-popcount driver. It does not guarantee a growing unweighted tail budget, placement within a short suffix, Cramér gaps, a bound on odd-divisibility runs, or the integer height-one wall. A useful next target is to price many distinct orders in the same moving tail, for example by controlling prime-sign discrepancies separately after several aligned low-address projections.
