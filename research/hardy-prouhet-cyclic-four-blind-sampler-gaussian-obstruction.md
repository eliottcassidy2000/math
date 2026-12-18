# The cyclic mod-four blind sampler costs one more bit in two full regimes

There are m switch groups with arbitrary contributions in Z/4, and up to e<m groups can be erased without notice. An equally weighted fixed list of boards must make the unweighted sum exactly uniform modulo 4 for every surviving set. Put n=e+1. This is the cyclic lift of the [elementary-abelian unit-weight theorem](https://github.com/eliottcassidy2000/math/blob/e15b34fdc7e4e926edbb66e8e51f2bd45f9f3ea0/research/fermat-prouhet-blind-erasure-unit-weight-finite-field-exact-budget.md), **not** its F4 case.

* **2^(n+1) boards always suffice.**
* This is sharp whenever **e is even**, or **m=e+1**, or **e=1**. In the remaining cases the only smaller candidate is 2^n boards. The stated proof does not rule that candidate out there.

## Construction: a path supplies the high bit

Pin m−n groups at zero. Use uniform independent bits B_1,...,B_n,T. On the first active group write X_1=B_1+2T; on active group j>1 write X_j=B_j+2B_(j−1) modulo 4. At least one active group survives. If its survivor set contains 1, T flips the high bit without changing parity. Otherwise the index just before the *first* surviving active group was not selected, and its B bit occurs exactly once as a high bit and nowhere as a low bit. In either case there is a fair high-bit toggle independent of the selected low bits, whose parity is also fair. This works despite ordinary mod-four carries. It requires arbitrary mobile contributions on the n active groups; extra immobile groups may be pinned.

## Lower bound: one all-odd board singles out a Gaussian valuation

Feasibility modulo 2 forces the board count to be a multiple of 2^n by the elementary-abelian theorem. Suppose it is exactly 2^n. By the [classification of minimum binary samplers](https://github.com/eliottcassidy2000/math/blob/e851327483a0f80e351d469bb5360d37fe22f48a/research/prouhet-blind-binary-wheel-sharp-odd-block-classification.md), the parity board consists of pins and n independent latent bits, each used on an odd-size block up to complements. Mark one representative from each block. Write X_1,...,X_n for the representatives and Y for the sum of the unmarked groups. Y has fixed parity on all boards: each block contributes an even number of copies of its latent bit to Y. For each nonempty I⊆[n], keeping Y and representatives in I is allowed, since it erases at most n−1 groups. It follows that the character sum of i^(Y+sum_(j in I) X_j) vanishes.

Expand the product to obtain the identity in Z[i]:
```
sum_boards i^Y product_(j=1)^n (1−i^X_j) = sum_boards i^Y.
```
In the (1−i)-adic valuation the left side has valuation **exactly n**. Each odd X_j contributes valuation 1; each even X_j contributes at least 2 (or annihilates the product). There is exactly one all-odd representative board, so its valuation-n term cannot cancel. Meanwhile the right side, because Y has fixed parity, is a Gaussian unit times a rational integer. Its finite valuation is even. This rules out 2^n boards for odd n, i.e. even e, including arbitrary nonlinear boards and repetitions.

If m=n then Y=0 and the right side is 2^n, of valuation 2n, also impossible for even n. If e=1 specifically, a four-board list is impossible for any m: the sum of all entries in the full reported column is 2 mod 4, as it is after deleting any individual group. Subtract the two sums to learn that every individual group contributes 0 mod 4 across the boards. Summing those zeros contradicts the full report. These show the claimed exact regimes. The first undecided case here is e=3,m=5.

For example, five groups and up to two erasures need **16** boards over Z/4, but only **8** over the additive group of F4. This says exactly where the binary quotient misses the cyclic carry at the *list-size* level. The path construction is a separate carry-aware alternative to a coordinate pin; it does not show that physical Prouhet supports realize any contribution for free, or that either sampler remains uniform after testing primality.

```js
for(let n=1;n<=8;n++){
 const N=1<<(n+1);
 for(let S=1;S<1<<n;S++){
  const c=[0,0,0,0];
  for(let b=0;b<N;b++){
   let v=0;for(let i=0;i<n;i++)if(S>>i&1)v+=(b>>i&1)+2*(b>>(i===0?n:i-1)&1);
   c[v&3]++;
  }
  if(c.some(x=>x!==N/4))throw Error([n,S,c]);
 }
}
```

## Sliding windows work at every binary precision

For output mod 2^h, use n+h−1 independent bits and let active group j contribute the h-bit window beginning at position j, with B_j in the units place and B_(j−r) at place 2^r. If j is the first surviving active group, subsequently surviving groups only add multiples of 2^(r+1) to the coefficient of B_(j−r). After conditioning on all other bits, the h consecutive bits through B_j therefore map bijectively to Z/2^h by reading the output one binary digit at a time. This gives 2^(n+h−1) boards, not claimed optimal at arbitrary h.

When m=n and h≥2, the unique all-odd board argument at a primitive 2^h-th root ζ again rules out 2^n boards: the product has valuation n at 1−ζ, but its value 2^n has valuation n·2^(h−1), by the Eisenstein shift of the cyclotomic polynomial.

```js
for(let h=1;h<=4;h++)for(let n=1;n<=6;n++){
 const q=1<<h,N=1<<(n+h-1);
 for(let S=1;S<1<<n;S++){
  const seen=Array(q).fill(0);
  for(let b=0;b<N;b++){
   let x=0;
   for(let j=0;j<n;j++)if(S>>j&1)x+=(b>>j)&(q-1);
   seen[x&(q-1)]++;
  }
  if(seen.some(c=>c!==N/q))throw Error([h,n,S]);
 }
}
```

## Update: the exact cyclic budget at every prime and depth

The sharp [cyclic group-ring lower bound in the parallel study](https://github.com/eliottcassidy2000/math/blob/73198d3228e724bae91ee3ad9aae8532d9c2a5fa/research/prouhet-blind-unit-weight-cyclic-prime-power-board-bound.md) and the sliding-window construction combine to close **all** cyclic prime-power cases, including the previously open mod-four case of three losses and five groups. If m groups must survive up to e deletions, put n=e+1 (the number of effective groups) and d=ceil(n/(p−1)). The exact minimum for modulo p^h is **p^(h+d−1)**. The lower bound holds for arbitrary equally weighted lists and forces divisibility by this number; the upper assumes n freely mobile groups. In particular five groups with three losses need 32 boards mod 4.

To attain it, pin m−n groups. Pack the n active groups into d nonempty bins of at most p−1 groups. Draw d+h−1 independent uniform base-p digits, and let every group in bin j use the same h-digit window, with lowest coefficient at index j. After deletions let c_j be the number of survivors in bin j; the first nonempty bin j has 1≤c_j≤p−1. In the weighted sum of the bin windows, the coefficient of its digit at place r has the form p^r(c_j+p·integer), because only later windows can also include that digit, at a higher place. Condition on all digits outside the first surviving window. Successively reading units through place h−1 solves for its h digits uniquely, using that c_j is a unit modulo p. No hypothesis on the *number* of nonempty bins remains.

The group-ring proof gives N in the n-th power of (1−z) in the integral cyclotomic-sum quotient. The reciprocal geometric sum has its first maximal denominator-growth direction at degree p−1, yielding p^(h+d−1) | N. This is stronger than separately checking characters; the construction now attains it also when n≥p². Examples: nine effective groups need 729 boards mod 9 (the earlier construction's upper was 2,187), and seven effective groups need 1,024 boards mod 16. Coprime prime-power targets combine by CRT: lower factors multiply and independent product lists attain them, provided the effective groups are mobile in the full target. Nonlinear prime conditioning is outside this result.

```js
for(const [p,h,r] of [[2,4,7],[3,2,5],[3,2,9],[3,3,7],[5,2,11],[7,2,14]]){
 const q=p**h,d=Math.ceil(r/(p-1)),N=p**(h+d-1),caps=Array.from({length:d},(_,i)=>Math.min(p-1,r-i*(p-1)));
 const window=Array.from({length:N},(_,b)=>caps.map((_,j)=>Math.floor(b/p**j)%q));
 function test(L){
  if(L.length<d){for(let c=0;c<=caps[L.length];c++)test(L.concat(c));return;}
  if(!L.some(Boolean))return;
  const a=Array(q).fill(0);for(const W of window)a[W.reduce((s,x,i)=>s+x*L[i],0)%q]++;
  if(a.some(x=>x!==N/q))throw Error([p,h,r,L,a]);
 }test([]);
}
```
