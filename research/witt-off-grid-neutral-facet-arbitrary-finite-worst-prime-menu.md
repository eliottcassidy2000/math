# One off-grid Witt facet selects an arbitrary finite menu of worst primes

The [oblique cutoff expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15e083335b58d53041c89c46b1636c60e07b5422/sources/effective-ridout-witt-oblique-facet-primitive-score.md) gives separate carry and strict endpoint terms. In the grid-aligned phase diagram the worst prime changes when the geometry changes. Here the geometry, normal, depth, and continuous proportion are **all fixed**, yet by changing only e's residue one can prescribe the unique worst prime from any given finite menu. This is a local asymptotic statement in the off-grid rational model, not a claim about the original integer-cutoff gate or absolute shtuka descent.

A concurrent [fixed-depth selector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/00ff3f60a218822a88a45c8a08fde8499ba4d6f5/sources/ramanujan-witt-off-grid-selects-any-prescribed-prime.md) works already at depth two by ranking positive and negative scores. The CRT version here instead enforces a stronger sign separation: the selected prime is the **only** one with a positive first-order score. It uses a depth chosen for the menu.

## Construction

Let Q be any nonempty finite set of primes and choose one auxiliary prime h≥5 outside Q. Take M=h·∏_(q∈Q)q and m=M slots. Fix an exponent r divisible by every q−1 (q∈Q∪{h}), with weights 1,p,…,p^r. Keep the same single strict facet s₁<1/M for every degree. Its primitive normal is the first coordinate and its flux multiplier is 1−m/M=0. The true count fraction expands as
```
R_p/A_p = F + (B/(e I p^r)) η_p + O(e⁻²),
η_p = ceil(e p^r/M) − e p^r/M − 1/2.
```
Here B>0 is the weighted facet measure, I>0 the full simplex integral, and the error is uniform over primes, by the cited expansion with fixed normals, cutoff, number of slots and exponent. The worst prime for the dimension gate **maximizes R_p/A_p**, rather than minimizing the endpoint term.

For a desired q∈Q choose
```
e ≡ M/h + ceil(q/2) M/q   (mod M).
```
The right side is strictly between M/2 and M: ceil(q/2)/q is between 1/2 and 2/3 and h≥5. Write g=ceil(q/2)M/q. Each summand is supported on just one prime in the CRT decomposition. By Fermat, multiplication by p^r leaves either summand unchanged unless p is its supporting prime, in which case it kills it. Thus the residue of e p^r mod M is exactly
```
M/h       if p=q,
g         if p=h,
M/h+g     otherwise.
```
All three residues are nonzero. Only the first lies below M/2. Consequently only q has positive endpoint term, by the fixed amount B(1/2−1/h)/(I q^r) in the 1/e coefficient; all other primes have nonpositive correction. The uniform remainder then proves that q is the unique minimizing prime for A_p/R_p at **all sufficiently large e in its marked progression**, simultaneously against every p. No assumption about prime distribution is needed.

## Same face, two clocks

For Q={2,3}, choose h=5. There are 30 slots and r=4. The face and weights are fixed. Degrees e≡21 mod 30 select prime 2; degrees e≡26 mod 30 select prime 3. The aligned-wall construction [counting both strict sides](https://github.com/eliottcassidy2000/math/blob/7e69875b134496285229b1738c19597d5b5fae79/research/witt-complementary-oblique-cuts-exact-prime-power-wall.md) reads whether the facet is on the lattice. Here **all residues in the comparison are off the lattice**; the fractional offset, including which half of the cell it lies in, is essential. [Divisor symmetry and unit quotients](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) suggests the useful separation: one component is killed while the other one is acted on by a unit. A single continuous facet score without the arithmetic mark cannot rank these primes.

The replay checks every residue class that a prime can have at each of three menu moduli. It also compares exact integer counts for {2,3,5,7} at e=21,26,51,56 in the example, without asserting that these finite degrees are already beyond the all-prime stabilization threshold. The unrestricted r-deep weighted count is ordinary coin change with one independent variable per slot and weight; restricting the first slot's total to t<e p^r/M gives the convolution formula used in the check.

```js
function ways(E,p,r,slots){const D=Array(E+1).fill(0n);D[0]=1n;for(let h=0,v=1;h<=r;h++,v*=p)for(let j=0;j<slots;j++)for(let k=v;k<=E;k++)D[k]+=D[k-v];return D;}
function part(m,r,e,p){const E=e*p**r,Q=ways(E,p,r,m-1),Z=ways(E,p,r,1);let A=0n,R=0n;for(let t=0;t<=E;t++){const c=Z[t]*Q[E-t];A+=c;if(m*t<E)R+=c;}return [A,R];}
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function modpow(a,n,m){let z=1;a%=m;for(;n;n>>=1){if(n&1)z=z*a%m;a=a*a%m;}return z;}
function menu(Q,h){
 const M=Q.reduce((x,y)=>x*y,h),r=[...Q,h].reduce((x,y)=>lcm(x,y-1),1);
 const P=Array.from({length:M},(_,p)=>p).filter(p=>gcd(p,M)===1||p===h||Q.includes(p));
 return Q.map(q=>{const g=Math.ceil(q/2)*M/q,e=M/h+g;
  for(const p of P){const z=e*modpow(p,r,M)%M,k=p===q?M/h:p===h?g:e;
   if(z!==k||(p===q?2*z>=M:2*z<M))throw Error("phase "+[M,q,p]);}
  return [q,e];
 });
}
const phases=[menu([2,3],5),menu([2,3,7],5),menu([11,13],5)];
const exact=[21,26,51,56].map(e=>{
 const a=[2,3,5,7].map(p=>[p,...part(30,4,e,p)]);
 const s=a.sort((x,y)=>x[1]*y[2]<y[1]*x[2]?-1:x[1]*y[2]>y[1]*x[2]?1:0);
 if(s[0][0]!== (e%30===21?2:3))throw Error("finite count "+e);
 return [e,s.map(([p])=>p)];
});
console.log({phases,exact});
```
