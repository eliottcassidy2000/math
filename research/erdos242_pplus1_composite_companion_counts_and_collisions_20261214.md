# All divisors, not just prime divisors, in the p+1 companion identity

On primes p≡1 mod 840, the [p+1 paired-residual identity](https://github.com/eliottcassidy2000/math/commit/9f4db27475fe9ca68619d37bd6981de325281d19) works for composite divisors too. Put n=(p+1)/2. Let R be the set of residuals obtained by taking d and 2d+1 for every d|n with d≡3 mod 4. For almost all primes in this progression, **|R|=τ(n)−I(p)**, where the overlap I(p) has bounded mean and an explicit limiting mean between **0.00587675 and 0.00589**. Thus more than 99.411% of primes in the progression have no overlap in this construction asymptotically (a lower bound). For each fixed ε>0, the number of these explicit successful residuals m≤p^ε is
```
(log p)^(log 2 + o(1))
```
for a relative density-one set of input primes. These are actual decompositions with distinct smallest denominators; no universal statement about exceptional inputs is proved.

## Exact construction and overlap

Write n=dk. Since p≡1 mod 8, n≡1 mod4, so both d,k are 3 mod4 and at least 3. At residual d take x=(p+d)/4 and other denominators 2kx and 2kpx. At residual 2d+1 take X=(p+2d+1)/4=d(k+1)/2 and other denominators pX and pX/(2d). Since k+1 is divisible by four, 2d divides X. These identities give the decompositions by direct substitution, and the specified first denominator is strictly smallest in each case (p>2d). No primality of d was used.

The two maps are individually injective. A cross-family overlap occurs exactly when d and 2d+1 both divide n, equivalently d(2d+1)|n since they are coprime. Thus
```
I(p) = # { d ≥ 3 : d≡3 mod 4, d(2d+1)|(p+1)/2 }.
```
For a fixed d, the probability over input primes tends to 1/φ(d(2d+1)) if gcd(d(2d+1),840)=1, and is zero otherwise: n is odd and is 1 modulo 3,5,7. The special role of the common input phase is explicit in this count. No independence across d is asserted.

The expectations have a uniform tail. For Y<d≤X^(1/5), apply [Montgomery–Vaughan's Brun–Titchmarsh inequality](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) to the combined modulus 840·d(2d+1) on p≤X, and divide by the dyadic input-prime count. This bounds the summed contribution by a constant times the convergent reciprocal-totient tail. For larger d the integer count, with or without primality or the input phase, is O(X·X^−1/5+√X): d≤√X and a single progression has at most X/[d(2d+1)]+1 integers. After dividing by the dyadic input-prime count this is o(1). The limiting mean is therefore exactly the sum of the displayed probabilities over eligible d. Truncating to a million, the rational bounds in the replay sum the terms using scaled integer division. Every prime factor of an eligible d(2d+1) is at least 11; for those primes ℓ−1≥ℓ^(9/10). Hence φ(d(2d+1))≥(d(2d+1))^(9/10), and the omitted integral tail is at most 2^−9/10 · (5/4) · 10^−24/5 <0.0000125. This gives the claimed bracket and the strict 99.411% lower bound by Markov. At d=11 the positive overlap event alone has limiting probability 1/220, so overlap is not identically absent.

## Typical count and the power-scale truncation

The signed divisor imbalance ∑_{d|n} χ₄(d) is zero as soon as a prime ≡3 mod4 occurs to odd valuation, by factorization. With relative probability 1−o(1), this happens: the distinct factors of that class have count (1/2+o(1))L, where L=log log X, and only a tight number of prime factors of n are repeated. The latter follows from the usual square tail: for Y<ℓ≤X^1/10 use Brun–Titchmarsh in the residue p≡−1 mod ℓ² and sum 1/φ(ℓ²); above X^1/10 the crude integer count is O(X^9/10+√X). Valuations of finitely many small primes are tight by the fixed-modulus prime theorem. The first and second shifted-prime moments give ω(n)=(1+o(1))L and the claimed half-density class count; one may truncate factors at X^1/10, since at most ten larger primes divide n. For these moments, congruences from one or two distinct auxiliary primes combine by CRT with the fixed progression, and the sum of the input-prime counting errors is controlled by [Bombieri–Vinogradov](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X2500747X). Mertens in the two classes mod 4 gives the means. Thus τ(n)=(log p)^(log 2+o(1)) typically, and exactly half its divisors are eligible, giving the claimed union formula.

For the small residuals, choose only squarefree products of prime factors ≤X^(ε/(16L)) and reduce to 0<ε<1. There are (1+o(1))L such factors, and at least one is 3 mod4, on a relative density-one set: the same two-moment proof gives the means L−log L+O_ε(1) and half this mean, respectively, and variance O(L). Since at most 2L are used on that set, every subset product d is ≤X^(ε/8), so also every companion 2d+1 is ≤p^ε eventually. Exactly half the subsets have d≡3 mod4. Their two images give at least 2^[(1+o(1))L]−I(p) distinct residuals. The upper bound follows from the full divisor count. This argument counts actual outputs of this construction; it does not bound the least residual for all primes.

**Archive draws.** The [March tiling overlap audit](https://github.com/eliottcassidy2000/math/commit/aaf50a4d08f843dee4b64723315d296258baa6bc) prompted subtracting the actual intersection rather than adding two counts. [August squarefree gap transfer](https://github.com/eliottcassidy2000/math/commit/b1e2d89be42f3c423cf742257a7aec6914962a44) prompted retaining a small squarefree subset that already realizes the right exponent. The [November Paley67 complementary readout](https://github.com/eliottcassidy2000/math/commit/8def9b8b0a5ec74e8de4f3621f80e4833bfa37b1) prompted testing joint overlap of the two readouts rather than assuming separate observables have separate support. These are transfers of viewpoint only.

## Replay: literal decompositions and limiting mean truncation
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function fs(P){const n=(P+1n)/2n, d=[];for(let a=1n;a*a<=n;a++)if(n%a===0n){if(a%4n===3n)d.push(a);if(a*a!==n&&n/a%4n===3n)d.push(n/a);}return [n,d];}
function replay(P){const [n,D]=fs(P), box=new Set(D),out=new Set(D),I=[];
 for(const d of D){const a=(P+d)/4n,b=a*(P+1n)/d,c=P*b,e=(P+2n*d+1n)/4n,f=P*e,g=P*e/(2n*d);out.add(2n*d+1n);
 for(const [x,y,z] of [[a,b,c],[e,f,g]])if(y<=x||z<=x||4n*x*y*z!==P*(x*y+x*z+y*z))throw [P,d];
 if(box.has(2n*d+1n)){if(n%(d*(2n*d+1n)))throw [P,d];I.push(d);}
 }
 if(out.size!==2*D.length-I.length)throw Error("cardinality");return [D,out,I];}
const z=1000000, v=new Uint8Array(z+1);for(let p=2;p*p<=z;p++)if(!v[p])for(let q=p*p;q<=z;q+=p)v[q]=1;
let rows=0, overlaps=[];
for(let p=841;p<=z;p+=840)if(!v[p]){let [D,O,I]=replay(BigInt(p));rows++;if(I.length)overlaps.push([p,...I.map(Number)]);}

if(rows!==395||JSON.stringify(overlaps)!=="[[128521,179],[383041,11],[703081,419],[808081,11]]")throw Error("witness table");
{
const P=1000000,F=new Uint32Array(2*P+2);for(let i=0;i<F.length;i++)F[i]=i;
for(let r=2;r<F.length;r++)if(F[r]===r) for(let n=r;n<F.length;n+=r)F[n]-=F[n]/r;
let low=0n,count=0;
for(let d=3;d<=P;d+=4)if(gcd(d,840)===1&&gcd(2*d+1,840)===1){const w=F[d]*F[2*d+1];low+=1000000000000000n/BigInt(w);count++;}

if(count!==35714||low!==5876756209580n)throw Error([count,low]);
}
```
