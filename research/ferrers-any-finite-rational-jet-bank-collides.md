# Every finite preset rational jet bank misses some Ferrers shapes

The [one-point construction](https://github.com/eliottcassidy2000/math/blob/9ffbd2e0678ea53c15a6494f932cf8db1d1041f8/research/reconnection-ferrers-collisions-every-rational-concentration.md) makes every positive rational concentration exceptional. The obstruction survives **any finite preset bank of positive rational concentrations**, even if each reports a prescribed finite number of derivatives. One can require the two different shapes to have the same draw count, the same number of nonempty labels, and the same maximum occupancy. This is for unbounded draw count and number of labels; it does not claim a collision for arbitrary fixed t or q.

## Prime valuations turn simultaneous evaluations into few equations

Write c_j = number of rows of length >j, so the Ferrers polynomial is F_c(x)=prod_(j≥0) (x+j)^(c_j). Fix rational concentrations x_i=a_i/b_i>0. Take unknown signed differences d_1,…,d_M and put d_0=d_(M+1)=0. Impose sum_j d_j=0 for equal degree. To force exact equality at x_i, impose for every prime p≤a_i+b_i M
```
sum_j d_j · v_p(a_i+b_i j) = 0.
```
The common denominators cancel because the degrees agree. These are at most sum_i π(a_i+b_i M) rows, which is o(M) for a fixed bank. Only the elementary zero density of primes is needed: remove multiples of the first k primes; the remaining proportion is at most their Euler product, tending to zero. To force derivatives of orders 1 through K_i to agree, add
```
sum_j d_j/(x_i+j)^k = 0,     1≤k≤K_i.
```
They are rational equations: these sums are the derivatives of log(F_c/F_{c′}), up to the known nonzero factorials and sign. Since F_c and F_{c′} are positive here, equality of the values and log derivatives gives equality of the ordinary jets. The number of added rows is independent of M. One may also prescribe equality of any fixed finite collection of rational linear marks on the columns, such as row-length power sums (successive differences of j^k).

Hence the homogeneous rational system has a nonzero rational kernel, in fact of dimension M−o(M), and clearing denominators gives a nonzero integer d. Realize it by taking c_j=B(M+2−j) for 0≤j≤M+1 with a common tail zero beyond, and replacing c by c+d on the second board. Choose integer B bigger than max_j(|d_j|+|d_(j+1)|). Both sequences are decreasing and positive through M+1; they agree at the first and last columns and have equal sums. They therefore define different shapes with the same draw count, same number of occupied labels, and same maximum row length. Distinct linear-factor multiplicities give different polynomials, even though all the prescribed jets agree. Choose q at least their common number of rows to obtain valid terminal likelihoods with the same normalizing factor.

This is an evaluated-data warning for the [complete Ferrers polynomial](https://github.com/eliottcassidy2000/math/blob/e320ce15db2157fe4dcba31fb35e78bb59a018b3/research/reconnection-terminal-ferrers-polynomial-compression.md). One exact transcendental evaluation, by contrast, is injective, since any difference polynomial has integer coefficients. None of this asserts robustness of finite-precision evaluation or indistinguishability for an unrestricted adaptive strategy.

## First joint collision at the two specified points 1 and 2

At draws t=30, the shapes (15,6,4,3,2) and (13,9,5,1,1,1) agree at both x=1 and x=2. After canceling common factors, the polynomial difference is
```
(x−1)(x−2)(6x²+83x+182),
```
so these are exactly its positive crossings. The replay finds exactly one colliding pair at t=30 and none below it among all unrestricted partitions. This minimum is for the **prescribed** pair of concentrations, not for any two positive crossings ([a different first double-crossing question](https://github.com/eliottcassidy2000/math/blob/d87b83205c97d0cc5e3725129e4a9d668de3bb89/research/reconnection-ferrers-crossings-prefix-sign-and-first-double.md)).

```js
function* par(n,m=n){if(!n){yield [];return;}for(let i=Math.min(n,m);i;i--)for(const x of par(n-i,i))yield [i,...x];}
const f=[1n];for(let i=1;i<=31;i++)f[i]=f[i-1]*BigInt(i);
let pair=null,count=0;
for(let t=1;t<=30;t++){
 const seen=new Map();
 for(const r of par(t)){
   const key=[1,2].map(x=>String(r.reduce((v,y)=>v*f[x+y-1]/f[x-1],1n))).join(",");
   if(seen.has(key)){if(t!==30)throw Error(t);pair=[seen.get(key),r];count++;}
   else seen.set(key,r);
 }
}
if(count!==1||pair.map(x=>x.join()).join("|")!=="15,6,4,3,2|13,9,5,1,1,1")throw Error("pair");
```
