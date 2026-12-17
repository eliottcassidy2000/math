# The exact Gilbreath hot head is unbounded on actual consecutive primes

The [sparse reset audit](https://github.com/eliottcassidy2000/math/blob/f4f2493fb21eddb539c446073f8fcc14b427bd0f/research/gilbreath-actual-prime-sparse-lucas-audit-through-fifty-million.md) measured a hot half-height head of at most 174 through 99,999,989. Its variable-head algorithm is exact, but a constant width is impossible at all heights. **For every m≥1, modulus M≥2 and size H≥2, infinitely many true prime prefixes have their first m interior right-edge half-heights all ≥H, and all divisible by M.** The indexing starts at the most recent half-gap; the finite block runs into the prefix's actual terminal prime. In particular an arbitrarily long initial run of zero parity can hide an arbitrarily long interval of nonzero and arbitrarily large integer half-heights.

This is an unconditional statement about the actual consecutive primes, not an admissible template or Dickson assumption. It does not assert a failed reset inequality or a nonunit height at the prime-2 wall.

## The all-subsets geometry

Choose B≥m+2 and let offsets be b_j=L·B^j (j=1,…,k), with L a positive multiple of 2M, of every prime at most k, and with L≥2H. Take any increasing subsequence of m+1 offsets. Write g_i=(b_(j_(i+1))−b_(j_i))/2 for its half-gaps. The adjacent ratio is at least B−1:
```
g_i ≤ b_(j_(i+1))/2,
g_(i+1) ≥ (B−1) b_(j_(i+1))/2.
```
If a positive row has consecutive ratio at least R≥2, its difference row is positive and has ratio at least R−1: for it, y_i=x_(i+1)−x_i≤x_(i+1), and y_(i+1)≥(R−1)x_(i+1). With B≥m+2, every row of this half-gap triangle therefore has only positive entries. All are multiples of L/2, so all are at least H and zero modulo M. Every candidate subset works; no assertion is made about which one the sieve selects.

## Ensuring the prime sites really are consecutive

Choose k at least the threshold for m+1 primes in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83188). The offsets are admissible: at primes at most k they are all zero, and at larger primes k offsets cannot occupy all residues. Apply the theorem with g=1. Some fixed subset of m+1 shifts gives consecutive primes for infinitely many translates. In the primary proof, distinct CRT primes cover unmarked positions before Maynard–Tao is applied; a maximal subset realized infinitely often then excludes the extra marked primes on a further infinite set of translates. That is the argument that converts a subset-stable statement into **actual consecutivity**, rather than assuming that an admissible packet ever occurs.

Translation changes neither the half-gaps nor any of their descendants. The first m interior right-edge half-heights at the last prime of this true packet are exactly the right edge of the half-gap triangle calculated above. No earlier primes can affect those cells: each one has its entire backward cone inside the packet. Since M and H were arbitrary, this also refutes a fixed modulus-only representation of those integer heights.

## Two different algorithmic consequences

1. Any strategy that assumes the entire right edge is already binary beyond a uniform index is false. A variable sparse algorithm or a different certificate can still be valid; this theorem does not prove a running-time lower bound for every algorithm.
2. The [shallow parity cap](https://github.com/eliottcassidy2000/math/blob/a6556b50b07e5f226afcacc9d125d3a30bd65231/research/fermat-gilbreath-next-prime-cap-from-224-local-parity-bits-through-100-million.md) cannot have a universal fixed width either, for a more specific reason than generic unbounded gaps. In any sufficiently long packet of genuine primes all in a single residue class mod 4, all its input half-gaps and hence the corresponding shallow hot-head parities are even. At a nonfinal prime late in the packet, the shallow all-zero parity prefix contributes zero to the lower bound on the true reset mass, yet the very next gap is divisible by four. The string theorem of [Shiu](https://doi.org/10.1112/S0024610799007863) already gives arbitrarily long examples of this cap obstruction. The lacunary construction proves more: selected zero residues can all hide genuinely hot cells.

This crosses the older [pinned Dickson packet card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) by sacrificing a prescribed packet and making the property hereditary under selection. The [previous finite guard-modulus exclusion](https://github.com/eliottcassidy2000/math/blob/ce8476792abdc62ac343d4b73ae12052b2831989/research/ramanujan-gilbreath-seven-smallest-guard-moduli-no-uint64-start.md) measured full realizations of four specific shapes; the selection theorem here cannot replace that sharper pattern-specific question. The all-height reset problem now needs a certificate that tolerates unbounded integer heads, rather than trying to prove the measured head width is uniformly bounded.

## Exact finite check of the hereditary tile argument (not a primality search)

```js
function check(m){
 const B=BigInt(m+2),L=60n,A=Array.from({length:2*m+2},(_,i)=>L*B**BigInt(i));
 function walk(b,i){
  if(b.length===m+1){
   let a=b.slice(1).map((x,j)=>(x-b[j])/2n),R=BigInt(m+1);
   while(a.length){
    if(a.some(x=>x<L/2n||x%(L/2n)))throw Error("positivity or divisibility");
    if(a.slice(1).some((x,j)=>x<R*a[j]))throw Error("ratio");
    a=a.slice(1).map((x,j)=>x-a[j]);R--;
   }
   return;
  }
  for(let j=i;j<=A.length-(m+1-b.length);j++)walk(b.concat(A[j]),j+1);
 }
 walk([],0);
}
for(let m=1;m<=7;m++)check(m);
```
