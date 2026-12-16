# A common Pell fold has only a subexponential divisor

The [square-root bound](https://github.com/eliottcassidy2000/math/blob/c5eedcdb076eea9573517efcdca194d8fcd2a0e0/research/collatz-pell-square-root-fold-bound-and-conditional-prime-relays.md) can be improved from a fixed power of the cyclotomic integer to **exp(O(√q))**. No radical conjecture is needed for this bound. The same estimate holds simultaneously for the two disjoint banks.

Let U=5+2√6, K=7+2√6, q odd, m=(q−1)/2 and U^m=A+D√6. Use S=A+3D and R=A+2D, the order-q and order-2q banks in the [disjoint relay construction](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md). For every exponent center c let I_c be the √6 coefficient of KU^c. For each integer N≥1,
```
gcd(SR,I_c) < K^N U^(q/N).
```
In particular N=ceil(√q) gives log gcd(SR,I_c) < (log K+log U)√q + log K.

## Proof

S and R are coprime by 1+2S²=3R². Modulo S, A=−3D and the Pell norm yields 3D²=1; hence U^(2m)=5−2√6 and U^q=1. Modulo R, A=−2D and the norm yields −2D²=1; hence U^(2m)=−5+2√6 and U^q=−1. The divisions are valid: the norm identities make 3 (respectively 2) invertible in the corresponding quotient. Thus U^q is a scalar unit modulo SR, not necessarily the *same sign* on its two factors.

Put g=gcd(SR,I_c). KU^c is a scalar modulo g. Instead of using this identity just once, choose n between 1 and N and an integer r congruent to nc modulo q with |r|≤q/N. The usual pigeonhole binning applies to the N+1 residues 0,c,…,Nc; this echoes the archive's [several-clock approximation step](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/05-knowledge/results/dickman_many_view_algebraic_clocks_arrow_hierarchy_20261210.md), now applied to a reflection exponent rather than a time gap.

K^nU^r is a scalar modulo g, because it is (KU^c)^n times a power of the scalar U^q. Its √6 coefficient J is an integer divisible by g. It cannot vanish: if K^nU^r were rational, its norm 25^n would make it ±5^n. Then (K/5)^n=±U^(−r) would be an algebraic integer. This would make K/5 integral by transitivity of integrality, contradicting its rational trace 14/5. Finally the two real embeddings bound |J| by K^n U^|r|/√6 < K^N U^(q/N). This bounds the whole shared divisor, not merely its individual prime factors.

## Consequences and limits

At each bank one may keep **any divisor** whose size exceeds the new bound, then use the earlier no-common-reflection argument on its prime-power factors. A uniform depth option is to cap a prime's retained valuation at 1+floor((N log K+(q/N) log U)/log p): if clipping occurs that prime alone already exceeds the bound, and otherwise the full bank is retained. For large q both full banks exceed the bound since log S and log R are linear in q. Thus the sufficient retained depth is O(√q/log p)+1, rather than a fraction of the potentially linear cyclotomic valuations.

A radical above exp(O(√q)) now suffices for prime-only readers. This is strictly weaker than the previous square-root-of-S threshold. It is **not** an unconditional radical lower bound or an unconditional prime-only theorem. The size estimate concerns these particular Pell relays on the existing square-join family.

The replay checks 2284 divisibility witnesses, counting both banks, on twelve prime targets.

```js
const U=[5n,2n],K=[7n,2n];
const mul=([a,b],[c,d])=>[a*c+6n*b*d,a*d+b*c];
function pw(x,n){if(n<0n){x=[x[0],-x[1]];n=-n}let r=[1n,0n];for(;n;n>>=1n,x=mul(x,x))if(n&1n)r=mul(r,x);return r}
const abs=n=>n<0n?-n:n, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const mod=(a,p)=>(a%p+p)%p;
let checked=0;
for(const q of [7,11,13,17,19,29,41,59,97,127,199,523]){
 const Q=BigInt(q),m=(Q-1n)/2n,[A,D]=pw(U,m),S=A+3n*D,R=A+2n*D;
 const N=BigInt(Math.ceil(Math.sqrt(q)));
 for(let c=-m;c<=m;c++){
  let n,r;
  for(let i=1n;i<=N;i++){const z=mod(i*c+m,Q)-m;if(abs(z)*N<=Q){n=i;r=z;break}}
  if(n===undefined)throw Error("pigeonhole");
  const witness=mul(pw(K,n),pw(U,r))[1],I=mul(K,pw(U,c))[1];
  if(!witness||witness%gcd(S,I)||witness%gcd(R,I))throw Error("witness");
  checked+=2;
 }
}
if(checked!==2284)throw Error("total "+checked);
```
