# One free direction simultaneously for every low XOR kernel

The recent one-spare-rank constructions of [Littlewood](https://github.com/eliottcassidy2000/math/commit/95dd3ac154d3d52591244bb3d93f2dda15b1545f), [Hardy](https://github.com/eliottcassidy2000/math/commit/d3f6697d49233cbcf56d5d392fd4ad5b7ce5e01b), and [Lagrange](https://github.com/eliottcassidy2000/math/commit/92dba5347352faf5d8921d0e3b54fe537e045582) fix a low XOR space, then choose a subsequence on which one extra even direction costs no unordered prime-sum pairs. The same direction can in fact pad **all low spaces on one board**, with an explicit common period and a low-bit depth that grows without bound.

Put H=2^h, q=2^n with n>h≥2, and set E=q−H (even, all high bits set). Label coordinate x by x+1. For **any** odd b<H, the pairs of difference E xor b have high coordinates u and (q/H−1−u); write v,v' for their low coordinates. Their positive-label sums become
```text
q−H+s,       s=v+v′+2.
```
As b and the pairs vary, s runs over every odd integer from 3 through 2H−1. Indeed v,v′ can be any low labels of opposite parity, and every indicated sum lies in their range. Thus padding universally across all low spaces is exactly the assertion that this whole odd window near q is composite; it is not a statement about actual consecutive greedy steps.

## One synchronized exponent clock

Let
```text
L_h = lcm { ord_p(2) : p odd prime, p<2H }.
```
Every exponent n>h with n≡h mod L_h works. At each odd s in the window, take any prime divisor p of s. Then q≡H mod p, so p divides q−H+s, and it is proper because q>H. Conversely, if the certificate insists on inheriting **some prime divisor of the smaller s** at each site, every prime s<2H forces its own order constraint; hence L_h is the exact least period of this universal inherited-divisor certificate. There may be other exponents making the whole window composite by different divisors.

For every W⊆F₂^(h−1), append E to W. The gap bit in position h−1 is zero in all those masks. Every new vector has one-bits above the gap; hence none is a full carry prefix, even a prefix of moving length. Simultaneously for **all** these W, one obtains
- one more independent direction;
- the *same exact unordered prime-sum pair count* as W (not just the same leading coefficient);
- the same set of carry prefixes, hence the same main-term fraction of actual successors by the [bounded-displacement/near-identity comparison](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888), whose adjacency approximation is independent of the prime-pair multiplicity correction.

Thus a whole nested chain of low spaces can be padded together, with no separate congruence per choice of survivor coverage. This is not padding two independent additional directions; all the constructions share the **same** added vector E.

## Growing low atlas on the same sequence

Since each ord_p(2) divides p−1, L_h divides lcm(1,…,2H). The classical Chebyshev bound gives log L_h=O(H), with natural logarithm. Choose n in the indicated residue class in [exp(C H),2exp(C H)] with C large enough. Along these boards H is comparable to log n, so h is log₂ log n + O(1). In particular the padding is universal over a dimension tending to infinity, and certifies an interval of length comparable to log n around q=2^n to be prime-free (the even integers are automatically composite). The [sharper shifted-prime LCM estimate used for Hardy's nested flags](https://github.com/eliottcassidy2000/math/commit/a45cdcf9ca21076a76ae2b9d9418200382384470) also applies here; the statement above only needs the elementary bound.

## Sharing the free direction with short reach as well

[Kantor's short-reach variant](https://github.com/eliottcassidy2000/math/commit/6b69535ca329e0d934fac3c63b77a84b8ec1e00c) treats a fixed low kernel. The entire low atlas can share this feature, with an exact clock. Let K be a power of two with 1≤K≤H. On q=K·2^ℓ rows use E=2^ℓ−H, for ℓ>h, i.e. reflect the middle block of bits from h through ℓ−1 and preserve the high block number t. Across all odd low words, the sums are
```text
(2t+1)2^ℓ−H+s,        0≤t<K,  s odd with 3≤s<2H.
```
The base value at ℓ=h is 2tH+s. These base values fill all odd numbers below 2KH except those congruent to 1 modulo 2H. The exact inherited-proper-divisor clock is
```text
D(H,K)=lcm {ord_p(2): p is an odd prime <2KH and p is not 1 mod 2H}.
```
For sufficiency choose, for each base value N, a prime divisor not congruent to 1 mod 2H (otherwise their product N would be 1 mod 2H). Its order divides D(H,K); hence it divides the new sum, properly when ℓ is sufficiently large. For necessity take each included prime p as its own base value. The factor 2t+1 is nonzero modulo p: if p<2H it occurs in the first block, and otherwise 2t+1≤2K−1<2H≤p. Preserving its only prime divisor forces ord_p(2) to divide ℓ−h.

For every low space W⊆F₂^(h−1) the added coset still has a zero gap bit and no carry prefix. The reach is at most 2^ℓ in the natural order, and at most 2^ℓ+16 in the clipped greedy order by the [positional comparison](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f). Thus choosing K=H and ℓ≡h with ℓ comparable to exp(C H²) gives simultaneous universality over dimension h−1 **and** relative reach O(1/√(log log q)) along a single sequence, by the Chebyshev bound log D(H,K)=O(HK). The window and finite-size ranks claimed here do not assert that two spare directions can be made free.

This is a subsequence result, not an unconditional prime-free window around every dyadic boundary. The unrestricted 64-row minimum remains 224.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function factor(s){for(let p=3;p*p<=s;p+=2)if(s%p===0)return p;return s;}
function order(p){let t=1n,v=2%p;while(v!==1){v=2*v%p;t++;}return t;}
function modpow(e,p){p=BigInt(p);let a=2n,v=1n;while(e){if(e&1n)v=v*a%p;e>>=1n;a=a*a%p;}return v;}
let rows=[];
for(let h=2;h<=9;h++){
 const H=2**h, S=[];
 for(let s=3;s<2*H;s+=2)S.push(s);
 const D=S.filter(s=>factor(s)===s).map(order).reduce(lcm,1n);
 const n=BigInt(h)+D;
 assert(S.every(s=>{const p=BigInt(factor(s));return (modpow(n,p)-BigInt(H)+BigInt(s))%p===0n}),"inherited divisor");
 const sums=new Set();
 for(let a=0;a<H;a++)for(let b=0;b<H;b++)if((a^b)&1)sums.add(a+b+2);
 assert(sums.size===S.length&&S.every(s=>sums.has(s)),"literal sum window");
 assert(BigInt(H)<(1n<<BigInt(h+1))&&n>BigInt(h),"every divisor proper");
 rows.push([h,S.length,String(D)]);
}
assert(rows[0][2]==="12"&&rows[1][2]==="60","small periods");
console.log(rows);
for(let h=2;h<=6;h++){
 const H=2**h;
 for(let K=1;K<=H;K*=2){
  const included=[];
  for(let p=3;p<2*K*H;p+=2)if(p%(2*H)!==1&&factor(p)===p)included.push(p);
  const D=included.map(order).reduce(lcm,1n),ell=BigInt(h)+D;
  for(let t=0;t<K;t++)for(let s=3;s<2*H;s+=2){
   let N=2*t*H+s,y=N,p;
   while(y>1){p=factor(y);if(p%(2*H)!==1)break;y/=p;}
   assert(y>1&&((BigInt(2*t+1)*modpow(ell,p)-BigInt(H)+BigInt(s))%BigInt(p)===0n),
          'universal short reach');
   if(factor(N)===N)assert((2*t+1)%N!==0,'prime base imposes period');
  }
 }
}
console.log('Universal short-reach clocks checked through h=6.');
```
