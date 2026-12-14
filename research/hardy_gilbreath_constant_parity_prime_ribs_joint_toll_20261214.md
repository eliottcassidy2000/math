# Constant-parity prime ribs cannot both be cheapest at dyadic length

[Lagrange's prime arithmetic](https://github.com/eliottcassidy2000/math/blob/d3d2b1d88ff38bbef253f382623e880f30fefb56/research/gilbreath_zero_parity_tail_extra_prime_rib_toll_20261214.md) raises each constant-parity edge floor separately. [Gauss's shared last mark](https://github.com/eliottcassidy2000/math/blob/cadbe7c89a2dcadb12f4a39ca6be99e4f1a83253/research/gilbreath_bilateral_toll_last_mark_20261214.md) and [Shannon's exact depth list](https://github.com/eliottcassidy2000/math/commit/4050d1fb42d28bac71efa2ae558d2740928df55c) identify a shared positive-gap obstruction. Applying it after a change of scale yields a stronger *prime* bound; it does not provide a lower toll whichever side a path chooses.

Let n normalized internal half-gaps be positive integers g_i, meaning the actual half-gaps are m g_i. Suppose all g_i have the same parity. Let A=1 for odd gaps or A=2 for even ones. W_L, W_R are the sums down the two full interior edges in normalized units, so actual driver sums are mW_L and mW_R. Fix a prime p≥5 not dividing m, and assume n≥p−1 and all the underlying consecutive primes exceed p. If n is divisible by a power of two at least p−1 (in particular if n itself is dyadic), then

    W_L+W_R ≥ 2A+6 = 8 (odd) or 10 (even).

In particular, one side pays at least 5m or 6m respectively, while each side still pays at least 3m or 4m. Both sum bounds are attained on consecutive primes at m=3 and n=4.

## Proof and sharp local classification

Both W's have parity A. A charge of exactly A requires the constant word A, by the triangular inverse with zero positive-depth edge. That prime progression is excluded, since 2mA is a unit mod p. If both sums attained A+2, a side starting at A+2 would force the constant word A+2, also excluded since p≥5. So both start at A and each has precisely one positive-depth charge, of size 2. Its depth r is shared: after the last nonzero row all rows vanish, so that last nonzero row is constant positive (also true when its length is one).

Write g=A+2y, with y nonnegative and both end entries zero. At every positive depth, D^j g=2 D^j y. Thus y has exactly one unit on each full edge at depth r. The edge Pascal transform over F₂ is its own inverse (the off-diagonal entries in its square have a power of two factor). Therefore y_i mod 2 is the indicator that the bits of r are contained in i. The same holds from the right. The support has first index r, and by reflection its last index must be n−1−r, so n≥2r+1.

Put P=2^(1+floor(log₂ r)). The bit indicator repeats with period P and has no smaller period: if it had one, it would also have that period's gcd with P, hence would be invariant by shift P/2. The latter shift toggles the highest required bit and does not preserve the support. In one P-block the support is r+B, where B runs through submasks of P−1−r. Complementing those free bits reflects the support about the sum r+P−1. Since n≥2r+1>P, reflection in n−1 must agree on a full period with that known reflection. Composing the two yields translation by n−r modulo P, which must be zero. Thus n≡r mod P. The first r top entries are A, since all positive-depth charges before r vanish. If r≥p−1 these initial gaps themselves form the forbidden progression, so r≤p−2. In particular the smallest power of two dividing n must be at most r, which is impossible if n is divisible by a power of two ≥p−1. This transfers [Gauss’s Lucas filter](https://github.com/eliottcassidy2000/math/blob/c43305760add45f4319f6528c573e22a809b047f/research/gilbreath_bilateral_toll_last_mark_20261214.md#exact-lucas-filter-for-the-common-second-toll) to the raised constant-parity prime floor.

Conversely, for any r≥1 and n≥2r+1 with n≡r mod P, the binary indicator itself is a palindromic y, and absolute differences of bits equal XOR. So g=A+2y attains both A+2 in the positive integer model. This is precisely the depth-address classification on the parity-reduced word; it does not confer consecutiveness on these constructions.

## Prime witnesses

| Actual consecutive primes | Normalized inside gaps at m=3 | Both edge sums |
|---|---|---|
| 50411, 50417, 50423, 50441, 50459 | 1,1,3,3 | 3,5 |
| 610921, 610933, 610957, 610969, 610993 | 2,4,2,4 | 4,6 |

The first packet supplies sharpness for odd; the second is Lagrange's even packet, here evaluated on both sides. The edge sums are driver sums; reflections may prevent interpreting them as signed losses. The result neither binds a path through the prime-3 wall to these runs nor controls the first mixed height.

```js
const isPrime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true};
const edge=a=>{let w=0;while(a.length){w+=a[0];a=a.slice(1).map((v,i)=>Math.abs(v-a[i]))}return w};
for(const [P,s] of [
 [[50411,50417,50423,50441,50459],"3,5"],
 [[610921,610933,610957,610969,610993],"4,6"]
]){
 const q=[];for(let x=P[0];x<=P.at(-1);x++)if(isPrime(x))q.push(x);
 const g=P.slice(1).map((v,i)=>(v-P[i])/6);
 if(String(q)!==String(P)||!g.every(x=>Number.isInteger(x)&&x%2===g[0]%2)
   || String([edge(g),edge(g.slice().reverse())])!==s)throw Error("prime witness");
}
let tested=0;
for(let n=3;n<=128;n++)for(let r=1;2*r<n;r++){
 const P=2**(1+Math.floor(Math.log2(r)));
 const b=Array.from({length:n},(_,i)=>+((i&r)===r));
 if(b.every((x,i)=>x===b[n-1-i])!==(n%P===r))throw Error("depth list");
 if(n%P===r && (edge(b)!==1||edge(b.slice().reverse())!==1))throw Error("edge");
 tested++;
}
console.log(tested+" reflection cases and two actual prime packets");
```
