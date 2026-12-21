# One free type kills the inventory support torsion

Generalize the [three-type anonymous crown support](https://github.com/eliottcassidy2000/math/blob/455faf4d721bcb89faaae95308c42bf522e338b6/research/hardy-gilbreath-crown-inventory-boolean-support-smith.md): at each of K≥1 identical sites there are d≥3 choices on each shore, with all pairs allowed except for a partial matching of s forbidden pairs. Relabel the two shores so that the forbidden pairs are (i,i), 1≤i≤s. Report only the prefix and suffix inventories, and put a one when some matching of the two inventories can be realized over the sites. Write n=binom(K+d−1,d−1).

| Forbidden pairs | Rational rank | Nonzero Smith factors |
|---|---:|---|
| s<d | 1+sK | all 1 |
| s=d | dK | dK−1 copies of 1, then K((d−2)K+d)/2 |

All remaining n minus rank factors are zero. For d=3,K=8, restoring just one of the three forbidden local pairs changes the 45-by-45 support matrix from rank 24 and final factor 44 to rank 17 with **all unit factors**. More allowed corner pairs can mean lower rank and less torsion because existence collapses distinctions.

## From matching to threshold blocks

Hall reduces support to a_i+b_i≤K for every forbidden type i. Any subset of the left copies containing two types sees all right slots; an unconstrained type also sees all right slots. At most one of the displayed inequalities fails. Thus the matrix is 1−∑_{i≤s}1[a_i+b_i>K].

If s<d, let X be the integer feature matrix with first column 1 and remaining columns 1[a_i=t] for i≤s and 1≤t≤K. The support matrix is X B X^T where B is block diagonal: first a 1, then s copies of the negative of the K-by-K matrix H_{t,u}=1[t+u>K], with t,u starting at 1. Every block is unimodular (reverse the columns to get a triangular array with diagonal ones). The feature matrix itself has a unit row minor: use the inventory entirely on one free type, and for each (i,t) the inventory with t copies of i and the other K−t on that same free type. Subtract the first row from every other selected row. Elementary integral operations therefore turn X into an identity block with zeros below it; the corresponding row and column operations on X B X^T exhibit all nonzero factors as units.

## No free type

Set s=d. The integer marginal map X' records m_i(t) including t=0. The relations among its rows over any field are precisely a common affine slope and d constants with their sum prescribed by that slope and K. To prove this, compare inventories differing by a unit transfer between types i and j while earlier counts at j are zero, using a third type to absorb all remaining copies. So the rank is d(K+1)−d=dK in every characteristic, and the image is saturated integrally.

The marginal image is cut out by d−1 equal-mass equations and the first moment ∑_{i,t}t m_i(t)=K v, where v is the common mass. These equations have a unit minor: use m_i(0) for i≥2 and m_d(1). Their saturated kernel has rank dK and agrees with the marginal image. These descriptions also hold modulo any positive integer.

For a marginal vector to be invisible to the support matrix, the cumulative tails F_i(u)=∑_{t>K−u}m_i(t) must sum to v on all inventories. Again by unit transfers and F_i(0)=0 one has F_i(u)=λu, giving m_i(0)=0, m_i(t)=λ for t>0 and v=Kλ. The first-moment identity is then exactly Dλ=0 with D=dK(K+1)/2−K². Over ℤ/m there are gcd(m,D) such invisible marginal vectors, each with m^(n−dK) preimages. Over ℚ only λ=0 is possible. The kernel counts for every m force the Smith factors in the table.

In particular, for the three-type crown the representative *integer count* tensor has only 2-primary torsion, while its existence support can have **any prescribed odd prime** p in its torsion: take K=2p−3, for which D=p(2p−3). The repeated wheel construction can supply at least K sites by repeating periods or selecting the ordered marks first; the calculation concerns the inventory quotient on these sites, not any realization of consecutive primes.

## Small modular check

```js
function inv(k,d){
 if(d===1)return [[k]];
 return Array.from({length:k+1},(_,j)=>inv(k-j,d-1).map(a=>[j,...a])).flat();
}
for(let d=3;d<=5;d++)for(let k=1;k<=6;k++)for(let s=0;s<=d;s++){
 const X=inv(k,d),D=k*((d-2)*k+d)/2;
 const A=X.map(a=>X.map(b=>+a.slice(0,s).every((v,i)=>v+b[i]<=k)));
 for(const p of [2,3,5,7,11,13,17,19]){
  const M=A.map(a=>a.slice());let r=0;
  for(let j=0;j<X.length;j++){
   const i=M.findIndex((a,i)=>i>=r&&a[j]!==0);if(i<0)continue;
   [M[i],M[r]]=[M[r],M[i]];
   for(let z=r+1;z<X.length;z++)if(M[z][j]){
    const u=M[r][j],v=M[z][j];
    for(let q=j;q<X.length;q++)M[z][q]=((u*M[z][q]-v*M[r][q])%p+p)%p;
   }
   r++;
  }
  if(r!==(s<d?1+s*k:d*k-+(D%p===0)))throw Error([d,k,s,p,r]);
 }
}
```
