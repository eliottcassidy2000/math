# Every twisted return of Rule 180 on a finite ring

**Theorem.** On a ring of size p, let S be the right shift, so (Sx)_j=x_(j-1). In moving coordinates let T act by
`(Tx)_j=x_j XOR [x_(j+1) AND NOT x_(j+2)]`.
The stationary Wolfram update is F=ST. The following counts every labeled solution of T^t x=S^s x, for t≥1 and any integer s. In particular it counts all stationary periods by setting s=−t and applying ordinary divisor inversion.

Set g=gcd(p,s), c=p/g and B=2^v₂(ct). Begin with one solution, the all-one row.
* Sum over all cyclic zero-one marker words r of length g with no adjacent ones (including cyclic adjacency), except perfectly alternating words. Lift r periodically to length p. Call j free if r_j=0,r_(j+1)=1. Break the free positions into stride-two runs. If every run length is <B, add 2^f, where f is the number of free positions in **one period of length g**. Otherwise add zero. The all-zero marker contributes one.
* If p and s are both even, put m=p/2 and h≡−s/2 mod m, with 0≤h<m. Add
  `2(2^D−1)`, where D is the polynomial degree of
  `gcd((1+X)^t−X^h, X^m−1)` over F₂.
  There is no alternating contribution otherwise.

## Proof

Use [Weil's cyclic version](https://github.com/eliottcassidy2000/math/blob/4e1eb188bd338069465179e823ecb0844f1d2c88/research/weil-rule180-cyclic-run-parity-transient.md) of the [finite Pascal-chain decomposition](https://github.com/eliottcassidy2000/math/blob/f85a01b9c44691c163921c042ddddcec3762ce31/research/rule180-run-parity-pascal-chains-exact-period-and-seam-delay.md). Unless the row is all ones there is a unique marker solution r_j=x_j(1−r_(j+1)), obtained by propagating backward from a zero. It is invariant under T, equivariant under S. Thus a returning row has S^s r=r and r repeats a word of length g. Conversely a nonalternating allowed r is realized by all choices of its free bits: the marked sites are fixed ones, sites r_j=r_(j+1)=0 are fixed zeros, and the free sites satisfy the marker equation regardless of their bits.

On a nonalternating marker, use the complemented bits y=1−x on free sites. Each stride-two chain has a fixed sentinel 1 at its upstream end and updates by a Pascal shear P. A chain of length l has exact period equal to the first power of two strictly greater than l, independently of its initial bits: with the sentinel included, P^q−1 for q>0 has leading shift power 2^v₂(q). If that leading shift index is at most l, the first affected site receives precisely the sentinel; otherwise no site changes. All chain anchors are physical sites and the shift by s gives each anchor orbit length c, with preserved within-chain coordinates. Along each such orbit, a return propagates the first chain uniquely by P^t (or its inverse according to the orbit orientation) and closes exactly when P^(ct) fixes it. The total number of bits picked across chain representatives is exactly f. This proves the first summand, including the no-chain case.

For an alternating marker phase the complemented free bits lie on a cycle of m sites. Orient its polynomial coordinate so X=S^(−2) on these sites. Now T multiplies by 1+X and S^s by X^h. Over F₂[X]/(X^m−1), the kernel of multiplication by A has dimension deg gcd(A,X^m−1): divide out the gcd, and the resulting coprime factor forces divisibility by the complementary factor of X^m−1. Odd s swaps the two phases and cannot return a nonconstant state since T preserves the marker on every non-all-one state. In either phase the zero vector is the already-counted all-one row. The two nonzero families cannot overlap by uniqueness of their markers. A state that visits all ones cannot later escape, so no discarded transient provides another twisted return.

## Consequences

* The only stationary fixed rows, at any ring size, are the two constants.
* There are exactly three stationary two-cycles if 6 divides p and none otherwise. Indeed t=2, s=−2 leave only the all-zero nonalternating marker; the alternating gcd is with X²+X+1, which divides X^m−1 precisely when 3 divides m. The two alternating phases then contribute 3 states each. Their free-bit vectors come from the length-three period with even weight, repeated around the free cycle. Thus the six nonconstant states already live at spatial period six, not at arbitrarily long new spatial periods.
* On an odd ring, no nonconstant row has odd stationary period: for s=−t with t odd both g and c are odd so B=1, which permits no free sites. This is a stationary statement whereas unconditional cyclic marker-chain periods refer to T.

## A short rational generating function

There is no need to enumerate the exponentially many marker words in the first summand. For fixed budget B, let C_g(B) denote just that summand (including the all-zero marker), and put

`D_B(z) = 1 − z − sum_(1≤j<B) 2^j z^(2j+1)`.

Then `sum_(g≥1) C_g(B) z^g = −z D'_B(z)/D_B(z)`. This gives a coefficient recurrence of order at most 2B−1; terms of degree above g may be dropped for any one count.

To see the formula, use a reset state Z meaning that at least two consecutive zero markers have just appeared. Any legal nonalternating cyclic word visits it. A first return to Z is either a single zero, or the word `1(01)^(j−1)00` encoding a chain of j ones, with 1≤j<B. The latter route has length 2j+1 and weight 2^j, since each marked one determines one free bit in the base word. The deterministic weighted parser has internal states for a chain's current length and whether the first zero after its last one has appeared. Outside Z it is acyclic. Its determinant is therefore one minus the first-return polynomial: every nontrivial directed cycle in the determinant expansion must visit Z. A legal cyclic word has exactly one closed labeled lift (its Z locations are recognizable), so its weight is counted by the trace of the gth power of the parser matrix. The formal log-determinant identity now gives the displayed rational series. For example B=2 has denominator `1−z−2z³` and its first counts are 1,1,7,9,11,25. This coefficient recurrence only evaluates the sentinel part; it does not erase the alternating cyclotomic contribution.

### Replay

Plain JavaScript; checks all 936 ring-size, time and shift triples with p,t≤12 against full state enumeration.
```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const v2=t=>{let k=0;while(t%2===0){k++;t/=2}return k};
const mod=(j,n)=>(j%n+n)%n;
const bit=(x,j,n)=>(x>>mod(j,n))&1;
const rot=(x,s,n)=>{let z=0;for(let j=0;j<n;j++)z|=bit(x,j-s,n)<<j;return z};
const step=(x,n)=>{let z=0;for(let j=0;j<n;j++)z|=(bit(x,j,n)^(bit(x,j+1,n)&(1-bit(x,j+2,n))))<<j;return z};
const deg=x=>x===0n?-1:x.toString(2).length-1;
const pgcd=(a,b)=>{while(b){while(a&&deg(a)>=deg(b))a^=b<<BigInt(deg(a)-deg(b));[a,b]=[b,a]}return a};
const power=t=>{let q=1n,b=3n;while(t){if(t&1){let z=0n;for(let r=q,i=0n;r;r>>=1n,i++)if(r&1n)z^=b<<i;q=z}t>>=1;let z=0n;for(let r=b,i=0n;r;r>>=1n,i+=2n)if(r&1n)z|=1n<<i;b=z}return q};
function formula(p,t,s){
 let d=gcd(p,mod(s,p)),C=p/d,limit=2**v2(t*C), ans=1;
 for(let m=0;m<1<<d;m++) {
  let ok=true,free=0;
  for(let j=0;j<d;j++)if(bit(m,j,d)&&bit(m,j+1,d))ok=false;
  if(!ok)continue;
  for(let j=0;j<d;j++)if(!bit(m,j,d)&&bit(m,j+1,d)){
   free++;
   let k=0;while(k<limit&&k<d&& !bit(m,j+2*k,d)&&bit(m,j+2*k+1,d))k++;
   if(k>=limit||k===d){ok=false;break}
  }
  if(ok)ans+=2**free;
 }
 if(p%2===0&&s%2===0){
  const m=p/2,h=mod(-s/2,m);
  const f=pgcd(power(t)^(1n<<BigInt(h)),(1n<<BigInt(m))^1n);
  ans+=2*(2**deg(f)-1)
 }
 return ans;
}
let checks=0,stationary=[];
for(let p=1;p<=12;p++){
 const count=Array.from({length:12},()=>Array(p).fill(0));
 for(let x=0;x<1<<p;x++){let y=x;const rotated=Array.from({length:p},(_,s)=>rot(x,s,p));
 for(let t=1;t<=12;t++){y=step(y,p);for(let s=0;s<p;s++)if(y===rotated[s])count[t-1][s]++;}}
 for(let t=1;t<=12;t++)for(let s=0;s<p;s++){let f=formula(p,t,s);if(f!==count[t-1][s])throw Error([p,t,s,f,count[t-1][s]]) ;checks++}
 stationary.push([p,count[0][mod(-1,p)],count[1][mod(-2,p)]])
}
console.log({checks,stationary});
```

This is a complete control calculation, not a statement about an infinite fixed-seed Rule 30 column or about actual consecutive-prime differences. The precise Gilbreath bridge occurs on the sentinel chains, which propagate binary differences; the alternating register is the extra information needed when the seam changes boundary type.

### Parallel extensions

The [independent marker-series calculation and odd-period classification](https://github.com/eliottcassidy2000/math/blob/05e44422e45d9ab3c0d2b35a6f1da229e83726c0/research/rule180-twisted-return-marker-generating-function-odd-period-support.md) gives every odd divisor on even rings. The [sparse recurrence](https://github.com/eliottcassidy2000/math/blob/1e61a0d6138576de6384c4cdf042b1e30383c046/research/rule180-twisted-return-necklace-sum-linear-recurrence.md) evaluates the sentinel contribution in O(g) arithmetic operations. The [transient histogram](https://github.com/eliottcassidy2000/math/blob/3874c690cfa191fd721a92c33a28b6e9aab9386e/research/rule180-exact-transient-distribution-all-rings.md) counts the alternating-sector entry times.
