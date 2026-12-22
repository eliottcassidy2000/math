# Exact prime and root minimum for disjoint seven-cycle third-depth torsion

**Proved for the disjoint nonblind three-clock subclass, with rank seven and polygon size q≥2.** This sharpens [Heraclitus's rank-seven fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/243e9e64974fff1a43f4a20ce9e99a256808d346/research/heraclitus-project03-seven-cycle-sharp-third-depth-and-prime-price.md) and [Parmenides's incidence-polytope bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4c007674b102d46b9c9030ff0535e75019a812be/abstract-concepts/project03-cycle-minor-polytope-and-sharp-disjoint-three-cycle-prime.md). It is not global shtuka reconstruction.

The simultaneous minima are

- prime p = 182059122744415104337;
- half-length total B = 3373232152, hence **6,746,464,304 physical nonpivot roots**;
- counts (m,n,h)=(3373232153,3373232157,8), q=2.

The previous p=16000000011328000000417457 and B=618701290624 are thereby vastly reduced.

## Lower fence

For half-lengths l_i of the seven disjoint cycles, B=sum l_i≤min(m,n)-1. The incidence-polytope estimate is p³≤product l_i≤M(B), where M(B)=a^(7-z)(a+1)^z for B=7a+z, by pairwise balancing of integer factors. Also p-1=t q h mn for positive integer t, h≥8. Combining the continuous product bound and this inequality gives p>(t q h 49)^7. Any t q h≥18 already exceeds our witness; t q h=17 is impossible since q≥2 and h≥8. Thus t=1,q=2,h=8. Pairwise coprimality forces odd m,n; take m<n.

Since n≥m+2, we require
    (m-1)^7 ≥ 7^7 (16m(m+2)+1)^3.
The ratio of the two sides increases strictly for m>1: the logarithmic derivative is larger than 7/(m-1)-3/m-3/(m+2)>0. At m=3373232139 it fails, hence m≥3373232141. Below the asserted prime only 49 coprime odd pairs survive the product bound on p itself; 39 fail M(m-1)≥p³ and the remaining ten all fail Fermat base 2. The exact replay enumerates these without a heuristic prime search.

## Attainment and root minimum

Use six rows b_i e_i-e_(i+1), and a seventh row c:
    b = (481887935,481895653,481891391,481897596,481897408,481894128)
    c = (-7179657,-126921692,-4373454,-138869896,-95060640,-88383636,481868041)
By mixed-radix ceiling division, sum c_i product_(j<i)b_j=p³. The six-row minor on columns 2..7 has determinant +1, so Smith is (1,1,1,1,1,1,p³). The first six half-lengths are b_i; last is c_7=481868041, since the sum of negative magnitudes is 460788975≤c_7. The total is B=3373232152=m−1. Standard CRT allocation uses disjoint blocks of these sizes in the two first shores, filling any unused positive or negative traversals with the third-shore blind label 0. Each cycle uses 2l_i distinct labels as in the original construction. Thus distinct physical roots are symbolically certified, not individually enumerated. At this p, M(B-1)<p³≤M(B), so no smaller B works even at any larger p.

Primitive root 11 has order p−1: the complete set of prime divisors of p−1 is {2,47791,70583,3,17,22047269}, with m=47791·70583 and n=3²·17·22047269. Trial division certifies those factors and modular exponentiation certifies order. Order p−1 also proves primality, since a composite cannot have that many units.

## Exact replay (BigInt JavaScript)

```js
const p=182059122744415104337n,m=3373232153n,n=3373232157n,B=3373232152n;
const b=[481887935n,481895653n,481891391n,481897596n,481897408n,481894128n],c=[-7179657n,-126921692n,-4373454n,-138869896n,-95060640n,-88383636n,481868041n];
function pow(a,k,n){let x=1n;while(k){if(k&1n)x=x*a%n;a=a*a%n;k>>=1n}return x}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function prod(B){let a=B/7n,z=B%7n;return a**(7n-z)*(a+1n)**z}
const assert=x=>{if(!x)throw Error("check")};
assert(882n**7n>p);
let u=3373232139n;
assert((u-1n)**7n<7n**7n*(16n*u*(u+2n)+1n)**3n);
let all=0,fail=0,composite=0;
for(let a=u+2n;16n*a*(a+2n)+1n<p;a+=2n)for(let z=a+2n;16n*a*z+1n<p;z+=2n){
 if(gcd(a,z)>1n)continue; all++;let P=16n*a*z+1n;
 if(prod(a-1n)<P**3n){fail++;continue;}
 assert(pow(2n,P-1n,P)!==1n);composite++;
}
assert(all===49&&fail===39&&composite===10);
assert(p===16n*m*n+1n&&gcd(m,n)===1n&&m%2n===1n&&n%2n===1n);
assert(m===47791n*70583n&&n===9n*17n*22047269n);
let f=[2n,47791n,70583n,3n,17n,22047269n];
for(let x of f)for(let d=2n;d*d<=x;d++)assert(x%d!==0n);
assert(pow(11n,p-1n,p)===1n&&f.every(x=>pow(11n,(p-1n)/x,p)!==1n));
let D=0n,A=1n;for(let i=0;i<7;i++){D+=c[i]*A;if(i<6)A*=b[i];}
assert(D===p**3n&&c.slice(0,6).every(x=>x<=0n)&&-c.slice(0,6).reduce((a,x)=>a+x,0n)<=c[6]);
assert(b.reduce((a,x)=>a+x,0n)+c[6]===B&&B===m-1n&&B<n);
assert(prod(B-1n)<p**3n&&prod(B)>=p**3n);
```

## Three historical connections

- [S71e simplex-in-cube Hadamard volume](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/04-computation/simplex_cube_hadamard.py): determinant volume is the resource, but here the signed edge polytope rather than a Euclidean simplex determines the extremizers.
- [October finite radix fractions and block transport](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/05-knowledge/results/collatz_radix_families_20261018p.md): the exact carry and scale survive a radix change. Here ceiling division makes all six lower digits negative, so they can be packed into the opposite traversal budget of the final cycle.
- [S203 two-retained-port digit obstruction](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/session203/twoport-digit-obstruction/verify.py): retains the actual named boundary state before imposing a linear constraint; the chain's unit minor is precisely the extra integral information needed beyond the scalar determinant.

The analogous exact minimum at rank five and E=2, and cases with shared vertices or higher rank, remain separate questions.
