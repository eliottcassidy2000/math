# Seeded Gilbreath guards: the exact return state, cooling clock, and pulse budget

Let a binary guard b(t) drive j≥1 binary columns with the directed absolute-difference update, and place an integer-height column just after them. Write A=I+N over F₂, with N the shift from each column to the next. The binary state evolves as s(t+1)=A s(t)+e₁ b(t). The time Markov chain here is a finite, deterministic linear filter. This extends the [initially zero two-pulse result](https://github.com/eliottcassidy2000/math/blob/e007458f395e661b12d74f517f821370a5d48d1f/research/fermat_gilbreath_two_pulse_guard_return_and_drain_20261214.md).

## Unique cancellation seed and exact finite heat

For any finite packet, the unique binary seed leaving no output tail is
```
s* = sum over pulse times t of A^(−t−1) e₁.
```
At the first time after the packet, the actual state is an invertible translate of s+s*. A nonzero state cannot have an eventually zero last-column trace: taking forward differences repeatedly recovers all preceding columns, then invertibility contradicts nonzero state. Thus eventual silence and exact zero at the end of the packet coincide.

For two pulses at 0 and L, coordinate i of s* is 1 exactly when `(i−1) & L` is nonzero. Indeed the i-th entry of A^(−t−1)e₁ is binom(−t−1,i−1) mod 2, or equivalently binom(t+i−1,i−1) mod 2. Lucas/no-carry gives the disjoint-bit test. On this seed the exact finite output weight is
```
count{0≤u<L : u & (j−1) = 0} + [L & (j−1) ≠ 0].
```
For t=1,…,L, the intermediate state is A^(t−L−1)e₁ and the count corresponds to u=L−t. The read at t=0 adds the last bracket. Each such pulse removes one unit from the next column until it becomes binary.

If j is dyadic, cancelling a spacing not divisible by j changes exactly j−2^(log₂ j−wt(L mod j)) seed bits from the all-zero seed, at least j/2. For j=8, the seven-step packet leaves infinitely many pulses from the zero seed. The unique cancelling seed changes seven bits and transmits exactly two pulses before falling silent.

## A wrong seed has a sharp remaining cooling clock

Let i be the first upstream coordinate where the initial seed differs from s*. Let r=j−i. Because A is lower unitriangular, i is also the first nonzero coordinate just after the packet. All later traces have form
```
binom(t,r) + sum_{k<r} a_k binom(t,k) mod 2, for t≥0 after the packet.
```
Conversely every such trace is realized by some seed with that first discrepancy, by invertibility. Apply the Pascal prefix-minimum mechanism of [Gauss's constant-guard pulse budget](https://github.com/eliottcassidy2000/math/commit/afc5307530f21d44859430c192bdac91a3eb28c0) to this affine binomial class. The minimum number of pulses in every prefix is attained simultaneously by binom(t,r) mod 2, the indicator that t contains the ones of r. To see it directly, split a dyadic period in half at its highest time bit. If that bit is absent in r, the two halves repeat. If it is present, the two halves are u and u+h, with h in the smaller leading-binomial class. When a prefix includes the full first half and part of the second, its weight is at least the weight of h on that part; u=0 attains it. If it lies entirely in the first half, u=0 also attains the lower bound zero. Iterate and then add complete periods.

Consequently the exact worst further cooling time for a remaining level H≥2 is one plus the (H−1)-st zero-based time containing the mask r. This is conditioned on the first seed discrepancy, not on trace density alone.

## The worst number of guard pulses needed to reset any seed

Let T be the least power of two at least j. With arbitrary pulse choices over a full T-step clock period, the exact worst minimum number of input pulses over all binary seeds is
```
j       if j is a power of two,
T/2     otherwise.
```
For the proof identify a time t with its complementary T-address u=(T−1) xor t. The seed condition becomes `s_(k+1)=sum_{u supersets k} x_u` for 0≤k<j, where x indicates pulses and containment means bitwise. This is the first j entries of the Boolean zeta transform, invertible when all T entries are retained (in characteristic two the transform is its own inverse). When j=T the all-pulse solution is uniquely required for its syndrome. When j<T the full all-one pulse vector is in the kernel, since every addressed k has an even number of supersets. Consequently either a solution or its complement has weight ≤T/2.

For the matching lower bound let m=T/2. Since j>m, the first m entries specify the complete zeta transform of the bitwise XOR between the two m-address halves. Choose that XOR to be all ones; every paired slot must supply exactly one pulse. This is compatible with any remaining syndrome entries, by surjectivity. Thus m pulses are necessary in this worst case.

If only j consecutive time slots are available, their pulse-response columns are independent: the matrix of binom(−t−1,k) on j consecutive integer t and k=0,…,j−1 has determinant ±1 by successive finite differences. The solution then is unique and the worst number is j. Extra time slots can strictly save pulses without any change in the encoded state.

This is a guarded finite-interface model. Neither the seed nor the pulse packet is assumed to be supplied by the actual prime tape. The replay independently checks 576 two-pulse transports and 1,013 post-packet seed clocks.

```js

function hw(x){let c=0;for(;x;x&=x-1)c++;return c;}
let cases=0,halfcases=0;
for(let j=1;j<=9;j++){
 const mask=(1<<j)-1,F=(x,b)=>(x^(x<<1)^b)&mask;
 for(let L=1;L<=64;L++){
  let s=0,W=+(Boolean(L&(j-1)));
  for(let k=0;k<j;k++)if(L&k)s|=1<<k;
  for(let t=0;t<L;t++)if(!(t&(j-1)))W++;
  let z=s,u=0;
  for(let t=0;t<=L;t++){u+=z>>(j-1);z=F(z,+(t===0||t===L));}
  if(z||u!==W)throw Error([j,L,z,W,u]);cases++;
 }
 for(let s=1;s<=mask;s++){
  const i=31-Math.clz32(s&-s),r=j-1-i,T=2**Math.ceil(Math.log2(r+1));
  let a=0,b=0,z=s,last=-1;
  for(let t=0;t<2*T;t++){a+=z>>(j-1);b+=+( (t&r)===r );z=F(z,0);if(a<b)throw Error([s,j,t,a,b]);}
  if(a<2*T/2**hw(r))throw Error("density lower bound");
  halfcases++;
 }
}
console.log({cases,halfcases});

```

## First and second extra time slots

Write w=2^wt(j), and let τ be the number of trailing ones in the binary expansion of j. At horizons j+1 and j+2 the worst minimum pulse counts are exactly
```
j+1 − w/2,
j+2 − w + floor((w−w/2^τ)/2),
```
respectively. In particular at j=15, moving from fifteen to sixteen slots lowers the worst requirement from fifteen pulses to eight.

For N slots, the null relation code is the binary coefficient space of polynomials of degree less than N divisible by (1+z)^j. This follows directly from the unique-zero-seed transfer with denominator (1+z)^j, or from the consecutive-binomial response columns. For N=j+1 the sole nonzero null relation is the Pascal row (1+z)^j of weight w. In a coset choose between a word and its flip on those w slots; exactly w/2 may remain, while all the outside slots can be forced to one.

For N=j+2 the null relations are generated by that row and its translate by one. Their support overlap h counts pairs of consecutive submasks of j. The lowest τ bits give 2^τ-element consecutive blocks, each with one fewer consecutive pair than sites. Blocks are separated by a missing bit, so h=w−w/2^τ. On the union, split slots by membership in first row only, second row only, or both. The sizes w−h,w−h,h have the same parity because w is even. If all are even, the adversary can balance the zero/one counts in each block exactly, forcing half the union. If all are odd, choose imbalances of magnitude one with sign product negative; any addition of a relation flips two of the three signs, so the smallest weight is floor(half the union). These lower bounds are optimal because the four words have average weight equal to half the union. Every outside slot can again be forced to one. This proves the second formula.

The DP below independently checks the horizons j, j+1, j+2 and T through j=16 by a shortest-vector search for every syndrome.
```js
for(let j=1;j<=16;j++){
 const T=2**Math.ceil(Math.log2(j)), S=1<<j, D=new Uint8Array(S);
 const w=2**hw(j),tau=hw(j^(j+1))-1;
 const expect=new Map([[j,j],[j+1,j+1-w/2],[j+2,j+2-w+Math.floor((w-w/2**tau)/2)]]);
 expect.set(T,j===T?j:T/2);
 D.fill(100);D[0]=0;
 for(let t=0;t<Math.max(T,j+2);t++){
  let v=0;for(let k=0;k<j;k++)if(!(t&k))v|=1<<k;
  for(let a=0;a<S;a++){let b=a^v;if(a>b)continue;let x=D[a],y=D[b];D[a]=Math.min(x,y+1);D[b]=Math.min(y,x+1);}
  if(expect.has(t+1)){
   let m=0;for(let x of D)m=Math.max(m,x);
   if(m!==expect.get(t+1))throw Error([j,t+1,m,expect.get(t+1)]);
  }
 }
}
```
