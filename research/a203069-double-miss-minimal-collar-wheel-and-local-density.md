# Exact CRT coverage of the A203069 double-miss collar

In [Hardy's third-pair replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce), set
`B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}`.
The eleven sites p+B must be prime and p−36,p−34 composite (with the separately handled prefix). The progression p ≡ 47 mod 30030 suffices to force both composites, but misses the third actual center. Here is its exact minimality and the coverage gained by letting the divisibility witnesses vary.

## Cheapest fixed certificate

For a prime q let U_q be the residues on which every p+b with b∈B is nonzero mod q. For q=2,3,5,7, the combined set is precisely p≡47 mod 210. None of these four primes can certify either collar. At q=11 the allowed residues are {1,3,9}, with 3 certifying p−36 and 1 certifying p−34. At q=13 the allowed residues are {8,9,12}, with 8 certifying p−34 and no residue certifying p−36.

Fix a progression p≡r mod M required to lie in p≡47 mod 210 and certify both collars by fixed prime divisors, without ruling out the tuple. Each certificate prime must divide M. They must be distinct because they are odd and the sites differ by 2. The cheapest pair is therefore 11 for p−36 and 13 for p−34, and CRT forces r=47 modulo 30030. Prime powers cannot improve the modulus. More generally, a *finite family* of primes offered as possible divisors of a given collar must include a fixed one if it is to cover the entire progression: if no shared prime forces divisibility, the primes not dividing M each exclude just one progression-parameter residue, and CRT avoids them all. Here “certificate” means for p sufficiently large that divisibility forces compositeness, not a primality test at the exceptional prefix.

## Exact local coverage and its tail

Use the product wheel over q≤y and draw a uniformly random residue that avoids all eleven tuple divisors. Write n_q=|U_q|, a_q=1[36 mod q in U_q], b_q=1[34 mod q in U_q]. The relative proportions of surviving wheel classes with neither detected in the first collar, second collar, or either collar, respectively, are
```text
A_y = ∏(1−a_q/n_q),  B_y = ∏(1−b_q/n_q),  J_y = ∏(1−(a_q+b_q)/n_q).
```
That is, A_y and B_y are the individual no-divisor probabilities; J_y is the probability of no divisor in either. The double-certificate fraction is 1−A_y−B_y+J_y. CRT gives independence across primes, but not between the two sites: at each odd prime they use disjoint residues. Consequently J_y≤A_y B_y (strict for y≥11). This is also the sign of the covariance of the two collar-detection indicators.

| Largest wheel prime | Full wheel | Tuple-admissible classes | Both collars certified |
|---:|---:|---:|---:|
| 11 | 2310 | 3 | 0 |
| 13 | 30030 | 9 | 1 |
| 17 | 510510 | 63 | 11 |

For q>42 all thirteen offsets are distinct, so n_q=q−11 and a_q=b_q=1. Let W_y=∏(1−1/q) over q≤y. Factoring each of the above products gives positive constants c_A,c_B,c_J defined by the convergent ratios A_y/W_y, B_y/W_y, J_y/W_y². In all three products the local factors of the normalized ratio are 1+O(1/q²) for q>42, so the ratio at cutoff y is its limit times 1+O(1/y) by comparison with the sum over all integers above y. In particular the fraction *not* certified at both sites is
```text
(c_A+c_B) W_y − c_J W_y² + O(W_y/y).
```
The local covariance correction does not vanish after normalization: c_J/(c_A c_B)<1. Its factor at q>42 is exactly 1−1/(q−12)². The constants are also exactly the singular-series ratios for augmenting B by the first collar, the second collar, and both, respectively, by the definition of the local factors.

This proves a density statement on a **finite product of local residue menus**, not on actual eleven-prime centers. Because W_y tends to zero, the wheel fraction certified tends to one. The corresponding statement about counts of actual centers would still need a prime-tuple asymptotic on B (or another comparably strong lower bound). It is not implied by the finite replay or the local density.

## Replay

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const mod=(r,q)=>(r%q+q)%q;
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43];
const A=q=>Array.from({length:q},(_,r)=>r).filter(r=>B.every(b=>mod(r+b,q)!==0));
const local=P.map(q=>[q,A(q).length,+A(q).includes(36%q),+A(q).includes(34%q)]);
const assert=(x,m)=>{if(!x)throw Error(m)};
assert(JSON.stringify(local.slice(4,9))===JSON.stringify([[11,3,1,1],[13,3,0,1],[17,7,1,0],[19,8,1,1],[23,12,1,0]]),'small local table');
let R=[0],M=1;
const output=[];
for(const q of P.slice(0,7)){
 const allowed=new Set(A(q)); const next=[];
 for(const r of R)for(let t=0;t<q;t++)if(allowed.has((r+t*M)%q))next.push(r+t*M);
 M*=q;R=next;
 if(q<11)continue;
 const S=P.filter(p=>p<=q),hit=(r,a)=>S.some(p=>mod(r-a,p)===0);
 const both=R.filter(r=>hit(r,36)&&hit(r,34));
 output.push([q,M,R.length,both.length]);
 if(q===13)assert(both.join()==='47','unique minimum wheel class');
}
assert(JSON.stringify(output)===JSON.stringify([[11,2310,3,0],[13,30030,9,1],[17,510510,63,11]]),'wheel counts');
console.log(output);
```
