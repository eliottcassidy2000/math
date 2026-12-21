# The anchor-chain tower is sparse on primes and almost primes

The [anchor-chain transfer](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md) gives exact repeatable moves, but cannot by itself cover all prime targets. For every fixed r>=1, the number of its Hamilton-path counts H<=X with at most r prime factors counted with multiplicity is **O_r(X^(24/25))**. This is a different, explicitly bounded family from the [B/C/D sparse almost-prime result](https://github.com/eliottcassidy2000/math/blob/5b66b7537fc27c9b7f25618f8e83a1946fba2793/research/littlewood-chan-pak-marked-tower-sparse-almost-prime-spectrum.md).

## Divisor locks and growth

Use the old states (A,O,E,P) and read H=A+2E+P, S=A+O+E+P. After a positive gap O=E=0 and P>=2A. For proof, after any number of zero gaps from such a post-positive state, O>=E: the complementary inequality A+E>=O is preserved since the new A+E−O equals E+O+P, and the new O−E equals the old A+E−O. Thus S>=H when the next positive gap is read, and its new P>=2S>=2H=2A.

Decompose a word into an initial block of zero gaps and its first positive gap, subsequent zero blocks each followed by a positive gap, and trailing zeros. A subsequent block with **no** zeros is a rank-one lock: it sends (A,P) to (H,2^t H). If the previous common gcd is G then the new common gcd is the old H, and H/G>=3. All the transfers are integral and preserve every already carried divisor. A final count with Ω(H)<=r can therefore contain at most r such locks. This deliberately leaves the nontrivial 13-zero lock in the admissible bank, making the upper bound simpler.

Let Z be the zero-gap transfer and put u=Z^k(1,0,0,0), v=Z^k(0,0,0,1). For k>=0, H(v)>=H(u) and S(v)>=S(u): check k=0,1,2 directly; at k=3 the vector difference is (0,0,0,1), and Z is nonnegative. Thus for the nonlocked block k>=1 followed by a gap t>=1, the gain factor is bounded below by its value at the allowed ratio P/A=2:
```
b(k,t) = [H(u)+2 H(v) + 2^t (S(u)+2 S(v))]/3.
```

## A certified subcritical sum

At s=24/25, the sum of b(k,t)^(-s) over k,t>=1 is **less than 0.992160**. The finite certificate below upper-bounds each term to an integer grid with denominator 10^8. For tails, two zero moves at least double both H and S on nonnegative states, directly from the transfer. Also 2^(-s)<13/25. These facts dominate the t-tail at fixed k and both parity classes of the k-tail by geometric series.

```js
const den=100000000n;
const Z=([a,o,e,p])=>[a+2n*e+p,a+e,o,p];
const H=([a,o,e,p])=>a+2n*e+p,S=a=>a.reduce((x,y)=>x+y,0n);
function up(N,D){
  let l=0n,r=den;
  const R=den**25n*D**24n, P=N**24n;
  while(r-l>1n){const m=(l+r)/2n;
    if(m**25n*P>=R)r=m;else l=m;
  }return r;
}
let u=[1n,0n,0n,0n],v=[0n,0n,0n,1n],sum=0n,tailt=0n,tailk=0n;
for(let k=1;k<=22;k++){
  u=Z(u);v=Z(v);
  const U=H(u)+2n*H(v),V=S(u)+2n*S(v);
  if(k<=20){
    for(let t=1;t<=20;t++)sum+=up(U+(1n<<BigInt(t))*V,3n);
    tailt+=up(V,3n);
  }else tailk+=up(V,3n);
}
const T=tailt*13n**21n/(25n**20n*12n)+1n;
const K=tailk*13n*25n/(12n*12n)+1n;
if(!(2n**24n*13n**25n>25n**25n) || sum+T+K!==99215909n)throw Error();
```

The first block has a finite s-power sum because H and S at least double every two zero moves and its positive weight grows as 2^t. The same argument applies to trailing zeros and to words with no positives. The locked blocks have their own finite weight sum bounded by the sum of (1+2^t)^(-s); allowing only a bounded number of them gives finitely many interleavings with the subcritical nonlocked stretches. The sum of H^(-s) over all words satisfying Ω(H)<=r is therefore finite. Each distinct count at most X contributes at least X^(-s), proving the bound. No claim is made about unrestricted tournaments, and the result identifies an exact growth obstruction rather than concluding that the Chan–Pak target is false.
