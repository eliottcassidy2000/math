# Decimal significant digits erase a signal that binary mantissas retain

The [binary mantissa decoder](https://github.com/eliottcassidy2000/math/commit/faae7ea524dc6b5269bc293962c7dc916643bd3d) works because a prime-degree Mersenne factor adds an integer plus a tiny correction to a binary logarithm. Changing radix can reverse the result. For every integer radix B≥2 which is **not a power of two**, the same padded laws become indistinguishable in any fixed number of base-B significant digits. The limiting digit law is Benford, independently of the original denominator. Even b growing fractional mantissa digits are erased when b≤(1−ε)log_B log Y, for fixed ε>0.

The padding here uses all odd fresh prime degrees through Y except a fixed finite set. This density matters: unlike the binary recovery result, the mixing theorem does not allow deleting an arbitrary bank of primes.

## The phase turns into a circle walk

Let the original denominator d be sampled from either old law, and let p be active independently with probability 1/p. The observed phase is log_B of the padded denominator modulo 1. Put α=log_B 2, and θ_p=log_B(2^p−1)=pα+O_B(2^(-p)). When B is not a binary power, α is irrational. The Fourier multiplier from the independent padding alone is

    m_Y(k) = product_(p odd fresh ≤Y) [1−1/p + e(k θ_p)/p],

where e(x)=exp(2πix). For each fixed nonzero k, (log Y)m_Y(k) tends to a finite nonzero complex constant. More quantitatively, for every fixed A and 1≤k≤(log Y)^A,

    |m_Y(k)| ≪_(B,A) log log Y / log Y.

Here the constants can depend on the fixed exclusions from the bank. This estimate also applies after multiplying by any original phase law, whose Fourier coefficients have modulus at most one.

## Why the prime rotations mix

[Matveev's bound for two logarithms](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper) implies ||nα|| ≥ c_B n^(−κ_B). Apply Dirichlet approximation to kα with denominator q≤X^(1/2). Its error satisfies |qkα−a|≪X^(−1/2); the lower bound gives q≳X^(1/(2κ_B))/k. Thus if X≥X₀=(log Y)^C with C sufficiently large depending on A,B, then X^(1/(4κ_B))≪q≤X^(1/2). The standard [Vinogradov–Vaughan estimate](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/37/0/102622/an-elementary-method-in-prime-number-theory), with bound (X/√q + X^(4/5) + √(Xq)) times a fixed power of log X, gives a power saving in Σ_(n≤X)Λ(n)e(knα), uniform for the specified k and X. Prime powers may be removed at a smaller cost. Partial summation with weight 1/(p log p) applied to the log-weighted prime sum yields

    Σ_(X₀ < p ≤Y) e(kpα)/p = O_(B,A)(1).

The angular correction O_B(k 2^(-p)) on this range is negligible. The part p≤X₀ costs at most Σ 1/p≤log log X₀+O(1). Expanding the logarithm of the product uses an absolutely summable O(1/p²) error. Hence log |m_Y(k)| ≤ −log log Y + log log X₀+O(1), giving the estimate. For fixed k one may keep X₀ fixed and partial summation gives convergence of Σ e(kpα)/p, even as a complex sum. The finitely many small factors are nonzero (all p are odd), so the limiting normalized multiplier is nonzero.

The [Erdős–Turán interval discrepancy bound](https://users.renyi.hu/~p_erdos/1948-03.pdf) with harmonic cutoff floor((log Y)²) now gives interval discrepancy O_B((log log Y)²/log Y). A rounded mantissa bin is an interval of this phase circle, with endpoint difference log_B((a+1)/a) for the integer bin a. These are its Benford probabilities. There are (B−1)B^b bins, so the variation from that common digit law is

    O_B( B^b (log log Y)^2 / log Y ).

Both old laws have the same limit, proving erasure at the stated growing precision.

## Why binary-power radices are different

A base-2^h mantissa bin at b fractional digits can always be coarsened to hb binary fractional mantissa bits. The powers of two in the significand interval sit exactly on the radix-bin boundaries, so the normalization shift is known from the bin; divide its integer code by the corresponding power of two and floor. Thus the binary decoder remains available in every binary-power radix. In base ten, by contrast, *exact* mantissas at any finite Y are still injective on odd denominators: the ratio of two distinct odds cannot be a nontrivial power of ten. The erasure is therefore an order-of-limits effect caused by finite rounding, not information lost by the exact phase or exponent drop alone.

As controls from other sessions: [the τ–φ clock experiment](https://github.com/eliottcassidy2000/math/commit/2e19c792d8369dbbef19c160ae1b5c54cb6424a0) prompted testing exact commensurability rather than a numerical match; [the Rule 30 precision audit](https://github.com/eliottcassidy2000/math/commit/db554e4ba6442ab6d6d7011a496896c04e5cee82) suggested checking literal bins; [the runner arc-width argument](https://github.com/eliottcassidy2000/math/commit/276dfb805ead65cf3f3240a409198f7562d9a1de) suggested bounding interval discrepancy before forming a larger union. The present clock law is not a lonely-runner estimate.

## Exact finite replay

The original 105/5607 pair with two small truncations. All mantissa bins and probabilities are integer computations; the finite values do not estimate the asymptotic rate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function old(M){let x=1n,n=0n,H=new Map();do{
 x=2n*x%M;n++;const k=gcd(M,x-1n);H.set(k,(H.get(k)||0n)+1n);
}while(x!==1n);return [H,n];}
function bin(D,R,b){
 let P=1n,Rb=R**BigInt(b);
 while(P*R<=D)P*=R;
 return Rb*D/P;
}
const [A,ra]=old(105n),[B,rb]=old(5607n),cases=[];
let states=[[1n,1n]],den=1n;
for(const p of [5n,7n,13n,17n,19n,23n,29n,31n,37n,41n]){
 const F=(1n<<p)-1n;den*=p;states=states.flatMap(([D,w])=>[[D,w*(p-1n)],[D*F,w]]);
 if(p!==13n&&p!==41n)continue;
 for(const [R,b] of [[2n,3],[2n,12],[4n,6],[8n,4],[10n,0],[10n,1],[10n,3]]){
  const H=new Map();
  for(const [D,w] of states)for(const [L,sc] of [[A,rb],[B,-ra]])for(const [d,m] of L){
   const k=bin(D*d,R,b);H.set(k,(H.get(k)||0n)+sc*w*m);
   if(R===4n||R===8n){
    const h=R===4n?2:3, k0=1n<<BigInt(h*b);
    let a=1n;while(2n*a*k0<=k)a*=2n;
    if(k/a!==bin(D*d,2n,h*b))throw Error("failed binary coarsening");
   }
  }
  const num=[...H.values()].reduce((a,b)=>a+(b<0n?-b:b),0n),D=2n*den*ra*rb,d=gcd(num,D);
  if(num*66n>D*25n)throw Error("TV expansion");
  cases.push([String(p),String(R),b,String(num/d)+"/"+String(D/d)]);
 }
}
console.log(cases);
```
