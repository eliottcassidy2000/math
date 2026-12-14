# One full Tate tower can hide a large code of pairwise distant surfaces

**Proved, within the two-period CRT family.** The [theta/polarization atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/11e7aceb1f53475df11dd349b542e36d33717d43/concepts/tate-thickness/rank-two-polarization-genus-and-theta-cycles.md) separates local congruence from integral maps. [Shannon's two-period Hom calculation](https://github.com/eliottcassidy2000/math/commit/f3d24b09117bb0382d34774a7774075392e90ed5) gives arbitrarily distant pairs. The same formula gives large *packings* of mutually distant surfaces inside a single all-prime paired Tate tower. The codes below operate on the hidden CRT signs, not on the visible Tate modules.

Take an odd squarefree modulus n with r prime factors, each at least P. The slopes are sign vectors in {±1}^r modulo simultaneous reversal. For relative sign vector u=ef write A=product of the plus primes and B=product of the minus primes. By the Hom calculation the degree is |ab|² for nonzero integers a,b with A|(b−a), B|(b+a). If a=±b, then |ab|≥min(A,B)²; both such cases give explicit isogenies of product A² or B². Otherwise |a|+|b|≥max(A,B), and |ab|≥|a|+|b|−1, since |a|,|b| are positive integers. Thus the product is at least
```
min( min(A,B)^2, max(A,B)−1 ).
```
If max(A,B)−1≥min(A,B)² we have the exact minimum degree min(A,B)^4. Both statements work without assumptions about the relative sizes of individual primes.

## Packings

Use the complement-quotient distance d_±(u,v)=min(d_H(u,v),r−d_H(u,v)). If it is at least d then both sign banks have at least d primes, and one bank has at least ceil(r/2). Consequently the pairwise minimum degree in such a code is at least
```
min( P^(2d), P^ceil(r/2)−1 )^2 .
```
A greedy code deleting the quotient ball of radius d−1 at each step has at least 2^(r−1)/sum_(i<d) binom(r,i) elements for d≤floor(r/2). In this range each ball lifts to two disjoint ordinary balls. Choose d=ceil(ceil(r/2)/2) for r≥3. Then a *single* paired tower contains a family of size 2^((1−H₂(1/4)−o(1))r), with pairwise degree at least (P^ceil(r/2)−1)². Here H₂ is binary entropy; the ball estimate follows from bounding the binomial partial sum by (r+1) times its largest coefficient and using the binomial theorem with success probability floor((d−1))/r. The exponent records the exponential packing size, not a claim of optimality at fixed modulus.

There is a particularly simple explicit code when r=2^k−1, k≥2: index primes by nonzero vectors x of F₂^k, and use slopes with signs (−1)^(u·x) for all u in F₂^k. Every relative nonzero word has 2^(k−1) minus signs and 2^(k−1)−1 plus signs. No two codewords are complements. This is the binary simplex code on projective points: at seven primes it is the complement of a Fano line in every nonzero word. It gives 2^k surfaces and pairwise degree at least (P^(2^(k−1))−1)². The two signs cannot be replaced by a count of fixed Tate points: those counts agree for all the surfaces.

## Seven-prime control

Take primes 3,5,7,11,13,17,19 in binary address order, modulus 4,849,845. The eight surfaces have seven possible relative slopes. Their exact minimum products are [435709,184041,1047524,11025,349504,394000,255389] and the smallest degree in the packet is 11,025² = 121,550,625. This is minimum geometric isogeny degree over all morphisms in the cited Hom dictionary, not just a particular itinerary. To compute each exact product it suffices to take a>0 with a≤|b|, since u²=1 allows interchange and simultaneous sign reversal. For each such a use the least nonzero absolute residue of ua (n if ua is zero). Once a² exceeds the best product found, no better pair is possible. The same packet has identical full paired towers at every coefficient prime.

```js
const primes=[3,5,7,11,13,17,19], n=primes.reduce((x,y)=>x*y,1);
const sign=(u,i)=>{let z=u&i,p=0;while(z){p^=1;z&=z-1}return p?-1:1};
const mod=(a,m)=>(a%m+m)%m;
function slope(u){
 let r=0;
 for(let i=0;i<primes.length;i++){
  const p=primes[i], c=n/p;
  let v=1;while(c*v%p!==1)v++;
  r=mod(r+sign(u,i+1)*c*v,n);
 }
 return r;
}
function minimum(u){
 let best=n;
 for(let a=1;a*a<=best;a++) {
  const b=mod(a*u,n), B=b?Math.min(b,n-b):n;
  best=Math.min(best,a*B);
 }
 return best;
}
const products=Array.from({length:7},(_,j)=>minimum(slope(j+1)));
const parts=Array.from({length:7},(_,j)=>{
 let A=1,B=1;
 for(let i=0;i<7;i++) if(sign(j+1,i+1)===1)A*=primes[i];else B*=primes[i];
 return Math.min(Math.min(A,B)**2,Math.max(A,B)-1);
});
if(products.some((v,i)=>v<parts[i]))throw Error('bound');
console.log({n,products,parts});
```
