# From the cubic Pell row to an exact Haar-unit Euler factor

The [reverse Pell atlas](https://github.com/eliottcassidy2000/math/blob/5a66eb9e28ee741a45a8eb6eb24358232d205f16/research/erdos_straus_reverse_pell_collision_atlas_20261214.md) gives the exact nonordinary double-row tail in the Haar model on profinite **units**, rather than all profinite integers. Fix m≥4, and let T_m(K) be the expected number of nonordinary double rows Y>K. Then
```
T_m(K) ~ C_m log K / (6 m^(8/3) K^(2/3)),
C_m = product over primes p not dividing m of (1 + r_p/p²),
r_p = #{x mod p : x(x+1)(x+2) = 1}.
```
For m=4 the replay certifies 1.0865<C_4<1.0869. No independence between different rows is assumed. The constant for Haar on **all** profinite integers is instead 1. This does not address first-witness existence.

## Proof of the local average

Use the first nonordinary row, written as Y=m n(1+m²n)(2+m²n), giving D=F(m²n) with F(x)=x(x+1)(x+2)−1. Each such n supplies τ(n) distinct unit classes. Write f(n)=n's row modulus D. The higher odd ladders contribute O_{m,ε}(K^(−4/5+ε)) because their unweighted count is O_m(K^(1/5)log(2K)) by the [divisor atlas](https://github.com/eliottcassidy2000/math/blob/97753e287dbb4c4f710c622c9e604ab86ae44d88/research/erdos_straus_extra_double_classes_asymptotic_20261214.md), and 1/φ(D)≪_ε D^(−1+ε); apply summation by parts.

The needed elementary mean is
```
sum_{n≤T} τ(n) f(n)/φ(f(n)) = C_m T log T + O_m(T).
```
Expand f/φ(f)=∑_{d|f} μ²(d)/φ(d). Terms d>T^(1/4) contribute o(T) in total: for each n they are bounded by τ(f(n)) times max_{d>T^(1/4)}1/φ(d), which is O_m(T^(−c)) for some c>0 by the elementary ε-bounds for τ and φ. For squarefree d≤T^(1/4), f has r(d)=∏_{p|d}r_p unit root classes if (d,m)=1, and none otherwise. The roots are units because F(0)=−1. On a fixed unit class e mod d, split n=uv at √T. Each u≤√T coprime to d allows precisely one progression of v, giving
```
sum_{n≤T,n=e mod d} τ(n)
  = (φ(d)/d²)T log T
    + O(T τ(d)log(2d)/d + √T).
```
Indeed inclusion–exclusion on u gives the logarithmic harmonic coefficient φ(d)/d and error O(τ(d)log(2d)); the overlap rectangle contributes O(T/d+√T). Summing errors against r(d)/φ(d) is O(T): the first series converges by the ε-bounds and r(d)≤3^ω(d), and the second is O(√T·T^ε) for any ε>0. The leading factor φ(d) cancels the one in the expansion, leaving ∑r(d)/d², the stated Euler product; its truncated tail is O(T^(−c)) by the same ε-bound. Finally f(n)~m⁶n³, and the cutoff is n>(K/m⁵)^(1/3)+O_m(1). Partial summation gives the displayed tail.

## Why 23, 89 and quadratic reciprocity actually appear

F(x) is y³−y−1 with y=x+1; its discriminant is −23. At odd primes p≠23, the sign of the permutation of its three roots under Frobenius is the quadratic character of −23: Frobenius multiplies the Vandermonde by the permutation sign. Thus quadratic reciprocity makes (p/23)=−1 imply exactly one root, while +1 allows zero or three, to be decided by the cubic. For example p=89 has the unique x=16; p=13 has no root despite positive quadratic sign. At 23 the roots are x=2 (simple) and x=9 (double). The first lifts uniquely through every power; F(9)=23·43 and F′(9)≡0 mod 23, so the double root does not lift even to 23². The Euler factor at 23 uses two distinct roots, not the higher-power count.

There is a second exact quadratic mark on every Pell level: with x=m²n and divisor pair {s²,xw²}, one has s²≡xw² mod D and (mw,D)=1. Thus n is a square modulo D, with explicit root s/(mw). For square n, D=(m√n w−s)(m√n w+s), and the factors have gcd at most 2, since gcd(s,m√n w)=1. For nonsquare n every odd prime divisor of D splits in the real quadratic field of the squarefree part of n. This is a different role for quadratic reciprocity from the discriminant character of the cubic.

The product interval in the replay uses primes through 10,000; the remaining factor is at most 1/(1−3/10000) by summing over all larger integers.

```js
const N=10000, F=x=>x*(x+1)*(x+2)-1, prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
const f=[2,3,5,7,11,13,17,19,23,29,37,41,47,89,3851].map(p=>[p,Array.from({length:p},(_,i)=>i).filter(x=>F(x)%p===0)]);
if(JSON.stringify(f)!=="[[2,[]],[3,[]],[5,[1]],[7,[4]],[11,[5]],[13,[]],[17,[4]],[19,[5]],[23,[2,9]],[29,[]],[37,[12]],[41,[]],[47,[]],[89,[16]],[3851,[3432]]]")throw Error("local roots");
const lifts=Array.from({length:529},(_,x)=>x).filter(x=>F(x)%529===0);
if(lifts.length!==1||lifts[0]%23!==2||F(9)/23!==43)throw Error("ramified fiber");
let a=1n,b=1n;for(let p=3;p<=N;p++)if(prime(p)){
 let r=0;for(let x=0;x<p;x++)if(F(x)%p===0)r++;
 if(r){const u=BigInt(p)**2n;a*=u+BigInt(r);b*=u;}
}
if(!(a*10000n>10865n*b&&a*10000n*10000n<10869n*b*9997n))throw Error("product interval");
console.log({f,lifts});

```
