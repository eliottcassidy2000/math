# A moving worst prime just above the depth-three Witt cutoff

The [exact crossover to prime 2](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3773c1e96d75077ee2624a3193dc6b2184e459bd/sources/effective-ridout-depth-three-exact-prime-two-switch.md) leaves a genuinely different boundary layer at the *bottom* of the allowed range. Use its same counts: A_p counts the two-slot weight-e p² bank with weights (1,p,p²), and R_p restricts first-slot weight below v p². Let L=A_4/R_4 where subscripts 4 here denote coefficients of p⁴, not evaluation at 4.

* At e=2v, the infimum is 2 and is not attained. Exactly d≤2 passes the strict gate d R_p<A_p at all primes.
* Fix a positive integer k and put e=2v+k. As v tends to infinity the minimum is attained and **every** minimizing prime satisfies p/v→4/k. Its value is L−(15k²/128+o(1))/v³. In particular no fixed finite bank of primes, even augmented by the limit at infinity, gives the exact minimum everywhere.
* This distinguishes real-valued minima, not necessarily the admissible integer d: rounding can erase the difference. It is a local count, not the missing geometric comparison.

## The central band

For first weight q p²+r, the r=0 contribution to the aggregate at q is
`Z(q)=(q+1)(e−q+1)(1+pq/2)(1+p(e−q)/2)`.
The sum for r>0 has w=(q+1)(e−q) and equals
`U(q)=w[(w/4−1/12)p⁴+(e+1)p³/4+(10−3q(e−q−1))p²/12−ep/2−1]`.
These are obtained by the same three remainder cases in the cited crossover proof. Z is symmetric about e/2; U is symmetric under q↔e−1−q and vanishes at q=e. Thus D=A−2R retains only Z at q=v,…,v+k and U at q=v,…,v+k−1. On the diagonal this is exactly the single balanced slice D=(v+1)²(1+pv/2)², giving the first claim.

Write coefficients with indices 0 to 4 and put C_i=D_i R_4−D_4 R_i. For fixed k>0 the central band gives
```
D_4 = k v⁴/4 + O(v³)
D_3 = k v³/2 + O(v²)
D_2 = v⁴/4 + O(v³)
```
The last line adds k nonzero-remainder coefficients of −v⁴/4 to k+1 zero-remainder coefficients of +v⁴/4. The other bank satisfies R_4∼(2/15)v⁵ and R_3∼v⁴/3, from the sums of w²/4 and (e+1)w/4 over q<v. Equivalently the integral of x²(2−x)² is 8/15 and that of x(2−x) is 2/3 on [0,1]. R_2=O(v⁴), since the degree-four summands from Z and U cancel at every q: their sum is q(q+1)(e−q)/2+5w/6. Also R_0=v(v+1)/2 and R_1=eR_0/2; D_0∼v² and D_1=eD_0/2 by the same summation. Hence C_0∼(2/15)v⁷, C_1∼(2/15)v⁸, C_2∼v⁹/30 and C_3∼−kv⁸/60.

For p/v=z on any compact subinterval of (0,∞), cross multiplication now gives uniformly
```
v³(A_p/R_p−L) → (15/8)z⁻²−(15k/16)z⁻¹ .
```
If p/v tends to zero, C_2+p C_3>0 and C_0,C_1>0 eventually, so such primes are worse choices than the eventual negative minimum. If p/v tends to infinity the scaled difference tends to zero by the same coefficient bounds and R(p)∼R_4 p⁴. The limiting function has its unique minimum at z=4/k; the [prime number theorem](https://dlmf.nist.gov/27.2.i) gives primes with p/v→4/k. These primes are strictly below L for large v, so the minimum is attained for each such v (the prime-indexed sequence tends to L). The two tail exclusions and the unique limiting minimizer then prove both asymptotics.

## Exact examples, no prime-gap assumption

At k=1 the minimizing primes for v=24,42,100,1000 are respectively 97,173,401,4003. Here is a BigInt replay. The tail check certifies every real p≥8v by shifting the comparison polynomial, not by stopping the prime scan at an arbitrary ceiling. The counts are scaled by 12.
```js
function parts(e,v){let a=Array(5).fill(0n),r=a.slice();e=BigInt(e);v=BigInt(v);
for(let q=0n;q<=e;q++){let n=e-q,y=n-1n;let C=[12n,6n*e,3n*q*n,0n,0n].map(z=>z*(q+1n)*(n+1n));
let B=[-12n,-6n*(q+y+1n),10n-3n*q*y,3n*q+3n*y+6n,3n*q*y+3n*q+3n*y+2n];
for(let j=0;j<5;j++){C[j]+=B[j]*(q+1n)*n;a[j]+=C[j];if(q<v)r[j]+=C[j];}}
return [a,r];}
function val(c,p){return c.reduceRight((a,x)=>a*p+x,0n);}
function choose(n,k){return k===0||k===n?1n:choose(n-1,k-1)+choose(n-1,k)}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2}
for(const [v,P] of [[24,97],[42,173],[100,401],[1000,4003]]){
 const [a,r]=parts(2*v+1,v), b=BigInt(8*v), p=BigInt(P);
 const c=a.map((x,i)=>x*val(r,p)-r[i]*val(a,p));
 if(!prime(P)||val(c,p)!==0n) throw Error("witness");
 for(let j=2;j<8*v;j++)if(j!==P&&prime(j)&&val(c,BigInt(j))<=0n)throw Error("finite bank");
 for(let j=0;j<5;j++)if(c.slice(j).reduce((s,x,i)=>s+x*choose(i+j,j)*b**BigInt(i),0n)<=0n)throw Error("tail");
}
```
