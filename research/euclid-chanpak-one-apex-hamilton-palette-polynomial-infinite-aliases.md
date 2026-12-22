# Infinite one-apex collision families for the Hamilton/palette polynomials

This extends [Gauss's opposite staircase order theorem](https://github.com/eliottcassidy2000/math/commit/aab2f967d96a738ba6d26b611216dc4e9076dce5). The joint Hamilton and two-transitive-shore counts, even when lifted to their full formal distance/height polynomials, do not reconstruct the named one-apex tournament. There are nonisomorphic and nonconverse pairs at arbitrarily large sizes.

For a strong apex word b of length m, denote p=#1,z=#0 and a=#adjacent 01. Define the polynomials
```
P_b(t) = sum_{j<i,b_j=1,b_i=0} t^(i-j-1),
Q_b(t) = t^p + sum_{i:b_i=0} t^(zeros before i + ones after i).
```
Gauss's formulas are H=2+a+P_b(2), F=Q_b(2). These polynomials keep every distance on the inversion side and every height of the palette staircase, not just their evaluation at 2.

A first equality witness (among words of equal p,z, excluding reversal-complement partners, with the census below) is the pair of length 17
```
b = 10001101010110010
c = 10010011100101010
```
Each has (p,z,a)=(8,9,5). Both have P coefficients low-to-high
```
6,4,4,3,3,3,2,2,3,2,1,1,1,1,0,1
```
and Q=2t^7+7t^8+t^9. Thus H=50509 and F=2560 on both. Direct inspection of the words verifies all coefficients, so no finite-search conjecture is needed for the collision. Each word has disjoint inverted pairs 10, so all directed triangles share the apex but not any single chain vertex. Hence the apex is the *unique* vertex whose deletion makes the remaining tournament transitive. Isomorphisms must map apex to apex and the chain's total order to itself. The two words differ and are not reversal-complements, so the tournaments are nonisomorphic even up to converse.

## Exact inflation

Let I_k replace every bit by k consecutive copies, for k≥1. Put S_k(t)=1+t+...+t^(k−1). Then
```
P_{I_k(b)}(t)= S_k(t)^2 P_b(t^k),
Q_{I_k(b)}(t)= S_k(t)Q_b(t^k)+(1−S_k(t))t^(kp),
a_{I_k(b)}=a_b.
```
Proof: an inverted pair at distance d in the original contributes k² inverted pairs with exponents k(d−1)+(k−1)+v−u for u,v from 0 to k−1. Their sum is t^(k(d−1)) S_k(t)^2. Each original zero of height h=zeros-before+ones-after gives k zeros at heights kh through kh+k−1, hence sum t^(kh) S_k(t). The exclusive no-zero palette contribution is t^(kp). An adjacent 01 boundary survives once and no new unequal boundaries arise. This proves all three equations.

Our pair therefore gives matching H,F and matching full polynomials for every tournament size 17k+1. The unique apex and distinct word arguments survive inflation. These are genuine infinite collisions, not an assertion based on the first few lengths.

## Finite minimality check for the stronger mark

Exhaust all strong words of lengths 2 through 17, group by (p,P coefficient list,Q coefficient list,a), and compare the reverse-complement canonical word. The stronger certificate has no nonconverse collision through length 16; length 17 has one or more (eight duplicate arrivals with the traversal below). Using just (p,H,F) the first collision is already length 13:
```
1001010011000 and 1011010000010, H=4293,F=432.
```
This statement is within fixed (p,z) and the given word model, not a claim about all tournaments.

```js
function signature(b){
 const m=b.length,p=b.reduce((a,x)=>a+x,0);
 const P=Array(m-1).fill(0),Q=Array(m+1).fill(0);
 let z=0,ones=p,a=0;Q[p]++;
 for(let i=0;i<m;i++) if(b[i])ones--;else{
  Q[z+ones]++;z++;if(b[i+1])a++;
  for(let j=0;j<i;j++)if(b[j])P[i-j-1]++;
 }
 return {p,P,Q,a};
}
for(let m=2;m<=17;m++){
 let M=new Map,N=new Map,un=0,unH=0;
 for(let n=0;n<1<<(m-2);n++){
  let b=[1,...Array.from({length:m-2},(_,i)=>(n>>(m-3-i))&1),0];
  let s=b.join(''),r=b.slice().reverse().map(x=>1-x).join(''),c=s<r?s:r;
  let {P,Q,a,p}=signature(b);
  let H=2+a+P.reduce((u,x,i)=>u+x*2**i,0),F=Q.reduce((u,x,i)=>u+x*2**i,0);
  for(let [map,k,mark] of [[M,`${p}|${P}|${Q}|${a}`,0],[N,`${p}|${H}|${F}`,1]]){
   let old=map.get(k);
   if(old&&old!==c){if(mark)unH++;else un++}
   else if(!old)map.set(k,c);
  }
 }
 console.log(m,un,unH);
}
```
A simple repair exists if the actual *score multiset* is retained along with the apex's score. Remove one p from the degree multiset. The transitive-chain outdegrees are m−i+1−b_i; they are weakly decreasing in i, so sorting them recovers all b_i. This emphasizes the distinction between these two global enumerators, score data, and the actual directed J table. It does not prove general reconstruction or the global Chan–Pak conjecture.

## Three archive connections

* [Artin's sharp 144-point joint fixed-point alias](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md): a family of separate local observations may preserve all visible marks even while missing literal joint identity; here the two entire polynomial profiles agree while the apex word differs.
* [Five-ray Grassmann moment alias](https://github.com/eliottcassidy2000/math/blob/9ac3b78f9253edc30d47e32238b652bea34e5487/research/grassmann_five_direction_first_four_moment_alias_partition_gain_20261214.md): first four factorial moments can coincide while higher structure differs; here *every* moment of each of the two tracked coefficient distributions agrees, so more moments of the same reads cannot help.
* [Gilbreath finite-defect Pascal orbit](https://github.com/eliottcassidy2000/math/blob/feffd5b7e8fb4b283bb4457dd960e5764b376e7d/research/gilbreath_finite_defect_clean_rail_entropy_pascal_orbit_20261214.md): a block rescaling turns t into t^k; for k=2^r the factor S_k(t) reduces mod 2 to (1+t)^(k−1), the full Pascal row. This is a literal shared polynomial stencil under inflation, not a proof of the prime-array wall or the Rule30 center-column prizes. The marked boundary distinguishes the alias, just as the rail's named defect is indispensable.

