# The eventual Gilbreath reverse-fiber period has over a million digits

The [harmonic slice identity](https://github.com/eliottcassidy2000/math/blob/73e7991dedabb8731ebecc3c27fe54c8927d9057/research/gauss-gilbreath-higher-apex-multiplicity-harmonic-law.md) describes the eventual multiplicity at fixed height h≥2 as the sum of two residue-class indicators modulo 2j for each j=1,…,m, where m=2,346,260. Its least period is divisible by **every prime √(2m)<p≤m**. This uses no assumptions on the offsets of the arithmetic progressions and holds for every fixed h. At this m there are exactly 172,302 mandatory primes (first 2179). Their product has approximately 1,017,201 decimal digits. The upper period lcm(2,4,…,2m) has approximately 1,018,848 digits. The periodic function is simple to evaluate by its congruence list; tabulating one complete cycle is a very different task.

To see that p is mandatory, take a primitive p-th root of unity and average the eventual periodic function against it over the common period L=lcm(2,4,…,2m). An indicator modulo 2j contributes zero unless p divides j. If p|j, its contribution is 1/(2j) times a p-th root. There are 2 floor(m/p)<p such terms. Group them by the residue in the exponent. Their rational coefficients are nonnegative, at least one is positive, and at least one is zero. The only rational dependence among 1,ζ,…,ζ^(p−1) is a multiple of the all-ones relation, so this Fourier coefficient is nonzero. An integer period must therefore be a multiple of p. In fact the same proof shows a prime power q=p^a is mandatory when p is odd, q≤m and 2 floor(m/q)<p: the polynomial Φ_q has equal coefficients on each family of p exponents spaced by q/p, and fewer than p nonzero coefficients cannot realize such a family.

The count of mandatory primes and the displayed rough decimal sizes can be reproduced by a small sieve and log sums; the divisibility statement is exact and independent of floating point. It concerns the fixed frozen Gilbreath ancestry and synthetic terminal inputs only.

```js
const m=2346260, bad=new Uint8Array(m+1);
for(let p=2;p*p<=m;p++)if(!bad[p])for(let j=p*p;j<=m;j+=p)bad[j]=1;
let count=0,first=0,L=0,U=Math.log10(2);
for(let p=2;p<=m;p++)if(!bad[p]){
 if(p*p>2*m){count++;first||=p;L+=Math.log10(p);}
 for(let q=p;q<=m;q*=p)U+=Math.log10(p);
}
if(count!==172302||first!==2179)throw Error("prime census");
console.log({count,first,lowerLog10:L,upperLog10:U});
```
