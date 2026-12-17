# Three-prime integer hexagons: two profiles at most, and two counting scales

This extends the [divisor-ratio test and semiprime asymptotic](https://github.com/eliottcassidy2000/math/blob/b53f4ca7fb6e855442f86e131a3de80cb7870f4a/research/integer-optimal-hexagon-divisor-ratio-and-semiprime-asymptotic.md) and the independent [prime-product wedge](https://github.com/eliottcassidy2000/math/blob/30d38f7b144fca2bd6272f67c374f9edbee3e084/research/integer-hexagon-odd-semiprime-prime-product-wedge.md). These are minimum integral bracket scales of spread-two optimal frieze hexagons, not equal-area Mondrian tilings.

Let m=pqr, 3≤p<q<r distinct primes, and I=[3/2,2]. Count profiles up to rotating the rays. The complete list of candidate ratios is
`q/p, r/p, r/q, max(r/(pq),pq/r)`.
Retain ratios in I; if p=3 and pq/r is in I, subtract one. This yields the exact number of profiles, at most two.

Indeed, cancel the gcd of the two divisors. A disjoint pair involving 1 has ratio at least 3. When one divisor is a product of two primes, the singleton must be r: pr/q>p and qr/p>q. The three single-prime ratios are distinct by unique factorization, and the remaining ratio, which uses all three primes, cannot equal any of them. Rotation identifies ratios t and 3/t. Among the listed pairs the only possible product 3 is (pq/r)(r/q)=p, when p=3; this follows by cancelling prime powers (among single-prime ratios a remaining denominator cannot disappear except in (q/p)(r/q)=r/p, which cannot be 3). If the cross split qualifies, r≥pq/2, so r/p≥q/2>2, and r/q can qualify only when p=3. In that case it occurs only in the pq/r orientation and is the duplicate. Without the cross split, all three single-prime ratios cannot qualify because (q/p)(r/q)≥9/4. At 231=3·7·11 the two qualifying ratios are 11/7 and 21/11, but they are one profile. The first two-profile scale is 345=3·5·23. The first cross-only scale is 665=5·7·19 (no prime pair qualifies). The replay verifies the first examples.

## Asymptotics for occupied scales
With L=log X and C = sum over odd primes p<q, q/p in I, of 1/(pq), the total number of occupied distinct odd squarefree three-prime scales up to X is
`(C+o(1)) X/L.`
In particular the order exceeds that of the semiprime slice by one logarithm. To see this, first require q/p∈I. For fixed p,q the count is max(0,π(X/(pq))−π(q)), hence its limit after multiplication by L/X is 1/(pq). Uniform domination follows because any nonempty term has q³≥p q² and p q²≤X, implying pq≤X^(2/3) by (pq)^(3/2)≤p q². Thus the normalized count is O(1/(pq)). The majorant sums: the inner comparable-prime sum is O(1/log p) by Chebyshev, and the outer sum of 1/(p log p) converges by the same bound in dyadic blocks. All other single-prime comparisons have q<r≤2q. For each p≤X^(1/3), q≤sqrt(X/p) and both q,r≤2sqrt(X/p); hence their count is O(X/(p L²)). Summing over p gives O(X log L/L²) by the elementary prime harmonic bound.

The cross split alone has a different leading term, and this stays unchanged after excluding *every* feasible single-prime split:
`(4 log(4/3)+o(1)) X log log X / L².`
Write a=pq, b=r. Then b/a∈[1/2,2/3]∪[3/2,2], ab≤X. The PNT and the [two-distinct-prime case of Landau's theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/912EC9C6F7F0978E0E40B93FB418934E/S0013091500021349a.pdf/div-class-title-a-simple-proof-of-a-theorem-of-landau-div.pdf#page=1) give density 2/L for b and 2 log L/L for a on fixed compact rectangles after normalization by sqrt(X). Excluding the single even prime subtracts O(Y/log Y) semiprimes up to Y; the restriction b>q is automatic for p≥3 as b≥pq/2>q. For a<ε sqrt(X), b≤2ε sqrt(X), and the two one-variable bounds give a normalized upper bound O(ε²) in the limit X→∞ first. Approximation by rectangles proves the area limit. The sector has area log(4/3): in coordinates u=ab/X, t=b/a its normalized area element is du dt/(2t), and both disjoint ratio intervals contribute log(4/3)/2. This proves the cross count and in particular the error bound needed in the total-scale calculation.

To remove cross candidates with a single-prime split, r/p is impossible. If r/q qualifies then p=3, which leaves only O(X/L²) possibilities since q,r≤2sqrt(2X). If q/p qualifies, a=O(sqrt X) comes from comparable primes and their count is O(sqrt X/L²), by the preceding semiprime wedge result (or its upper bound); b=O(sqrt X) gives O(X/L³) combinations. Neither affects the cross-only leading term.

## Exact replay
The columns are one profile, two profiles, cross-only (a subset of the first); rows use bounds 10^3 through 10^7. They are (25,2,4), (307,20,71), (2938,143,747), (26488,953,7034), and (233967,6468,61724). Compared the classification to all eight divisors for 1,290,874 distinct odd squarefree three-prime scales.
```js
const N=1e7, s=new Uint8Array(Math.floor(N/15)+2), P=[];
for(let i=2;i*i<s.length;i++)if(!s[i])for(let j=i*i;j<s.length;j+=i)s[j]=1;
for(let i=3;i<s.length;i+=2)if(!s[i])P.push(i);
const bounds=[1e3,1e4,1e5,1e6,1e7],rows=bounds.map(()=>[0,0,0]);
const f=(a,b)=>3*a<=2*b&&b<=2*a, gcd=(a,b)=>b?gcd(b,a%b):a;
let checked=0;
for(let i=0;P[i]**3<=N;i++)for(let j=i+1;P[i]*P[j]**2<=N;j++)
for(let k=j+1;P[i]*P[j]*P[k]<=N;k++){
 const [p,q,r]=[P[i],P[j],P[k]],m=p*q*r;
 const A=f(p,q),B=f(p,r),C=f(q,r),lo=f(r,p*q),D=lo||f(p*q,r);
 const z=+A+ +B+ +C+ +D- +(p===3&&lo);
 const ds=[1,p,q,r,p*q,p*r,q*r,m]; let brute=0;
 for(const v of ds)for(const u of ds)
  if(f(v,u)&&u%3&&gcd(u,v)===1&&m%(u*v)===0)brute++;
 if(z!==brute||z>2)throw Error([p,q,r,z,brute]); checked++;
 for(let a=0;a<bounds.length;a++)if(m<=bounds[a]&&z){
  rows[a][z-1]++;rows[a][2]+=+(D&&!A&&!B&&!C);
 }
}
console.log({checked,rows});
```
