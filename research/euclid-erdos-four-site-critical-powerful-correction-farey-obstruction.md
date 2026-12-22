# Four-site critical powerful attraction: exact local law, correction bracket, and the Farey-face obstruction

2026-12-22. Extends [Heraclitus's three-site sqrt22 theorem](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md) and Littlewood's four-site leading exponent / bounded-gcd X^(4/5-o(1)) construction. All are limiting CRT moments, not pointwise Erdős #367 bounds.

For four distinct offsets in [0,X], let A4=product_p J4/M_p^4 using the same local weights w(0)=w(1)=1, w(j)=p^(j/2) for j>=2, M_p=1+1/p+p^(-3/2)-p^-2. Put L=log X.

**Theorem.**
```
L + (sqrt(32)+o(1)) sqrt(L)/log L
 <= log max A4
 <= L + (sqrt(44)+o(1)) sqrt(L)/log L.
```
The lower coefficient is sharp among the fixed shape (0,g,2g,3g) with g variable. Achieving the upper coefficient would require common gcd X^o(1), four pairwise coprime, asymptotically powerful face denominators X^(1/2+o(1)), and four reduced fractions in an interval X^(-1+o(1)). The upper coefficient is a relaxation, not a claimed sharp order.

## 1. Exact four-leaf local integral
Let h be the minimum of the six pair-difference valuations, H3 the largest minimum among the four triple faces; delta=H3-h. Let B be the sum of the six valuations, s=B-6h-3delta. The ultrametric tree has a common trunk h, at most one triple branch of length delta, and total pair branch length s. The latter can be a single pair within a triple or two disjoint pairs after the trunk. If h>=2, write q=sqrt(p). Then
```
J4 = q^(2h+delta) [s+1+4/q+(1-s)/p] - p + 1 - p^-2.       (1)
```
In particular neither the assignment of pair lengths nor their split between disjoint pairs matters.

Below the common h-ball the expectation is 1-p^-2+(1-1/p) sum_(j=2)^(h-1) p^j = 1-p^-2+p^(h-1)-p. If no triple branch, the h-ball has empty child classes and each singleton has expected multiplier (q+1)/p relative to the h-ball weight. A pair branch adds one (1-1/p) shell per extra depth and ends with two singleton terms; summing gives p^h[1+s+4/q-s/p]. This yields (1) with delta=0. In the 3+1 case the nontriple part of the h-ball contributes p^h(1+1/q-1/p). The triple branch contribution is q^h times Heraclitus's three-leaf integral at H3 and H3+s, minus q^h times the triple shells through h, namely q^h{q^H3[s+1+4/q+(1-s)/p]-q^(h+1)(1/q+1/p)}. Cancellation gives (1). The formula also handles primes 2 and 3 when some splits are geometrically forbidden.

If h<=1 and H3>=2, the nontrivial weights of the fourth root and the triple have disjoint residue supports modulo p², so J4=J3(H3,H3+s)+M_p-1. If H3<=1, all nontrivial coincidences are disjoint pairs (at most two), or none; their J2 contributions add, with singleton terms. These cases are enough to bound every prime.

## 2. Global budget and error control
Define effective height T_p=h+delta/2 when h>=2, H3/2 when h<=1 and H3>=2, and zero otherwise. Always B>=6T_p. In the first two cases B-6T_p>=s. For four sites Δ=product of the six positive differences<=X^6, so sum T_p log p<=L.

At a common-trunk prime h>=2, (1) gives
```
J4/M_p^4 <= p^T (s+1) exp(4/sqrt(p)+O(1/p)).
```
The subtraction p makes no loss of order 1/sqrt(p) even when h=2. At a triple-only prime H3>=2 the normalized factor has the same bound but with coefficient 3 if H3=2 and 4 if H3>=3, by the exact three-site formula (the added fourth singleton is O(p^-1) relative to the main term). The factor s+1 is valid: the increment in the three-site expression is s q^H3(1-1/p), no larger than s times the baseline J3. At a prime with no active triple the factor is at most (B+1)^2 if B>=2, and <=1 if no pair has depth at least two. This follows from the two-site formula J2(k)<=k+2 and the disjoint decomposition.

Pay the logarithmic pair-tail factors using at most (B-6T)log p/12 plus a fixed constant over all primes. Indeed log(s+1)<=s log p/12 for all sufficiently large p; likewise 2 log(B+1)<=B log p/12 for B>=2 and sufficiently large p. At each of the finitely many smaller primes the excess over the linear bound has a finite supremum, independently of offsets. The O(1/p) errors over active primes sum to O(log L) by splitting at L. Thus
```
log A4 <= L/2 + (1/2) sum T_p log p + sum gamma_p/sqrt(p) + O(log L),
```
where gamma is 4 on common-trunk primes, 3 on triple-square primes and 4 on higher triple primes, 0 otherwise. The normalized inactive-prime product converges absolutely and is uniformly bounded above.

For the remaining correction, replace every common prime by a virtual triple cubic: the gain 4 is unchanged, while its cost T>=2 decreases to 1.5. A triple square costs 1 in height units and gains 3; upgrade to a cubic costs 1/2 and gains 1. Higher exponents can be dropped in this virtual optimization. This is exactly Heraclitus's two-tier budget with twice the logarithmic inventory, 2L. The Lagrange multiplier proof therefore gives sqrt(22)*sqrt(2)=sqrt(44) in the upper correction.

For the lower bound choose g constructed from p² for primes <=(1-o(1)) L/2, then multiply by a power of 2 to reach X/6<g<=X/3. On (0,g,2g,3g) every p>3 dividing g has a balanced tree with delta=s=0, so (1) contributes 4/sqrt(p)+O(1/p) above the exact log g height. The primes 2,3 cost only bounded factors, and all other primes have a convergent universal lower factor. By the prime number theorem and partial summation, the correction is 8 sqrt(L/2)/log L=(sqrt(32)+o(1))sqrt(L)/log L. Conversely in that fixed shape only the square-tier cost 2log p earns the first-order 4/sqrt p gain, so the same price argument proves sharpness in that shape.

## 3. What an improvement over the common trunk really requires
Write g for the common gcd and D_i for the gcd on the triple face omitting i divided by g. As Littlewood observes the D_i are pairwise coprime. Each reduced edge is divisible by the two complementary D_i, hence ∏D_i<=(X/g)^2. The effective height is at most log g+(1/2) log ∏D_i. It is necessary for any near-maximal leading coefficient that sum T_p log p=L-o(L), by the displayed bound.

Let C=sum T_p log p restricted to common-trunk primes h>=2. Virtual replacement above saves at least C/4 of that height budget (since T>=2). Thus if C>=epsilon L, the upper correction improves to sqrt(44)*sqrt(1-epsilon/4). Any sequence achieving sqrt(44) necessarily has C=o(L); the exponent-one common primes also contribute o(L) to log g since B-6T>=3 whenever h=1. Therefore log g=o(L). The same slack budget shows that exponents one among the D_i can only carry o(L) logarithmic mass. The face product must have log ∏D_i=2L-o(L). All six inequalities D_i D_j<=X/g then force log D_i=L/2+o(L) individually.

This is a literal Farey condition, not a metaphor. For reduced integer offsets b_i, at every D_i the three other b_j have a common residue. Let a be the CRT solution for these four residues and D=∏D_i. Then
```
b_i = a + (D/D_i) z_i
```
for integers z_i, with gcd(z_i,D_i)=1 because the omitted point differs modulo each prime of its own face gcd. Hence the four fractions z_i/D_i are reduced, pairwise denominators coprime, and clustered in an interval of length X/(gD)=X^(-1+o(1)). The denominators are X^(1/2+o(1)) and powerful up to a subpower squarefree factor. This separates free CRT face inventories from physical four-point realization. Littlewood's consecutive-square construction has span order t^5, face contribution t^4, and does not solve this near-Farey condition.

## 4. Historical connections and verification
- [Chan–Pak carriers as Farey darts](https://github.com/eliottcassidy2000/math/commit/a221af72d49832730fbbaeb38973b243c51f9012) identifies determinant labels as the gluing condition, here the six determinants z_i D_j-z_j D_i price the physical edge.
- [Five Hasse reads and the valuation-tree failure](https://github.com/eliottcassidy2000/math/commit/2c8062587146e23e4f5665d81077c90200d7611a) distinguishes what a local tree determines from additional unit marks. The exact J4 needs no such mark, but global realizability of its optimizing tree still does.
- [Denominator-only Farey returns and terminal cutoff](https://github.com/eliottcassidy2000/math/commit/29060c5b559fc9e9de8f6d341718b2ec8e3629ca) turns two denominator sizes into an exact geometric constraint. The four-face condition asks for four simultaneous short determinant gaps; independent denominator budgets alone do not certify them.

The following exact branch-residue sum verified 128 fixtures (48 pair-only, 68 triple, 12 balanced), using integer numerators in Q(sqrt(p)); no floating comparison of local moments.
```js
function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function pow(j,p){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}function w(j,p){return j<2?[1n,0n]:pow(j,p)}function val(n,p,m=100){let k=0;while(k<m&&n%p===0n){n/=p;k++}return k}
let count=0,types={};
for(let p of [2n,3n,5n,7n])for(let h of [2,3])for(let d0 of [[0,1,2,3],[0,1,2,4],[0,1,5,6],[0,1,3,7]])for(let variant of [0,1,2,3]){
 let a=[0n,...d0.slice(1).map(x=>BigInt(x)*p**BigInt(h))];
 if(variant===1)a=[0n,p**BigInt(h+1),2n*p**BigInt(h+1),p**BigInt(h)];
 if(variant===2)a=[0n,p**BigInt(h+1),p**BigInt(h),p**BigInt(h)+p**BigInt(h+2)];
 if(variant===3)a=[0n,p**BigInt(h+1),p**BigInt(h+1)+p**BigInt(h+2),p**BigInt(h)];
 let vals=[]; for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)vals.push(val(a[j]-a[i],p));let H=Math.min(...vals),K=Math.max(...vals);
 // Enumerate shells by residues of the four root branches rather than full modulus.
 let B=vals.reduce((z,x)=>z+x,0),tr=H;
 for(let o=0;o<4;o++){let xs=a.filter((_,i)=>i!==o),H3=Math.min(val(xs[1]-xs[0],p),val(xs[2]-xs[0],p),val(xs[2]-xs[1],p));tr=Math.max(tr,H3)}
 let delta=tr-H,s=B-6*H-3*delta,mod=p**BigInt(K+1),S=[0n,0n];
 let frontier=[0n],base=1n;
 for(let j=0;j<=K;j++){
  let next=[];
  for(let x of frontier)for(let t=0n;t<p;t++){
   let y=x+t*base, modulus=base*p, hit=a.some(z=>(y+z)%modulus===0n);
   if(hit&&j<K){next.push(y);continue}
   let cur=[1n,0n];
   for(let z of a){let v=val(y+z,p,j+1);cur=mul(cur,v===j+1?add(pow(v,p),pow(v-1,p)):w(v,p),p)}
   S=add(S,scale(cur,mod/modulus));
  }
  frontier=next;base*=p;
 }
 // scale p² numerator
 let f=mul(pow(2*H+delta,p),[(BigInt(s)+1n)*p*p+(1n-BigInt(s))*p,4n*p],p);
 f=add(f,[(1n-p)*p*p-1n,0n]);
 if(scale(S,p*p).join()!==scale(f,mod).join())throw Error([p,a,H,delta,s,S,f]);
 count++;let typ=delta? "triple":s?"pair":"balanced";types[typ]=(types[typ]||0)+1;
}return {count,types}
```
