# A shared phase bank reconstructs Witt taps without a common rail coloring

This extends [Hadamard's exact single-prime routing](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) in a different architecture. It uses [Neményi's hierarchy of genuine interactions](https://github.com/eliottcassidy2000/math/blob/e808b3a4dd673377be2190d5af772fb232d2550e/research/rh-witt-genuine-three-tap-cutoff-and-higher-order-dilation.md) as an interpolation degree and reuses the exact obstruction in [Littlewood's five-tap pentagon](https://github.com/eliottcassidy2000/math/blob/604e440293c39848ea2d3c8d8464f03d27221b39/research/littlewood-rh-witt-rail-local-global-chromatic-obstruction.md).

## Exact global read without a global assignment

Fix a finite modulus N=product p^k and a cutoff D. Each allowed independent tap a_j is annihilated by j modulo N. A phase λ reads the full truncated product P_λ(T)=product_j(1+λ a_j T^j) modulo T^(D+1). We seek L(T)=sum a_j T^j from a constant linear combination of these products minus their known constant 1. It is enough to work over a finite free ring extension A/(Z/N).

At prime p^k, let d_p be the largest size of a subset J of distinct taps satisfying sum(j : j in J)≤D and sum(k−min(k,v_p(j)) : j in J)<k; d_p=0 is allowed. Exactly these monomials can be nonzero. Put d=max d_p. Then **d phase products suffice simultaneously at every prime, and fewer cannot work in this fixed scalar-linear model**, even over a free extension with larger residue fields. This is not a lower bound for arbitrary coefficient algorithms.

Sufficiency. Choose a common extension degree f such that p^f−1≥d for every p|N. By CRT choose a monic polynomial of degree f over Z/N whose reduction at each p is irreducible; its quotient A is finite free and each local residue field has p^f elements. Choose d common phases (CRT on A) whose residues are nonzero and pairwise distinct at every p. The polynomial P_λ−1 in λ has degree ≤d and vanishes at λ=0. The Vandermonde matrix for powers 1 through d is invertible since all phases and their pairwise differences are units. Its coefficient-of-λ row gives L, which is in the original ring. If d=0 there is nothing to reconstruct.

Necessity. At a prime with d_p=d, choose a surviving subset of cardinality d. Its subsubsets survive and supply every order r=1,...,d. Toggle the selected r amplitudes between zero and their minimum valuation, with all other taps zero. The alternating Boolean difference of all 2^r products isolates the monomial of order r; the one-tap targets isolate precisely order 1. Dividing its nonzero p-power as a congruence gives, modulo p, sum(w_i λ_i^r)=[r=1] for 1≤r≤d. With fewer than d observations, the polynomial λ times the product of (λ−λ_i) over their distinct nonzero residues has degree ≤d, vanishes at every observation, and has a nonzero coefficient of λ. This contradicts the moment conditions. This last argument also works for phases with zero residues, repeats, or a product of residue fields (project to any nonzero residue field).

## Two phase products on the named pentagon

Use N=30, D=100 and taps 40,2,66,3,45. At the three primes the conflict union is the cycle on those labels in that order. The only possible three-tap candidates are 40+2+66=108 at 2 and 66+3+45=114 at 3, both out of range; 5 has only two taps. Thus d=2 although the physical routing needs three colors. Take θ²+θ+17=0 over Z/30. It is irreducible after reduction at 2,3,5, so θ,θ−1 are units. One common pair of reads is 1 and θ:
   
    L = [θ²(P_1−1) − (P_θ−1)]/(θ²−θ).

There is no physical reassignment of taps as the prime changes. Both products receive every tap. This does not refute the three-color result: a phase product is a global nonlinear reading, not an independently editable additive return rail. Likewise [Euler's physical footprint lower bound](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) still applies to the original architecture. The phase bank is not yet an unweighted bounded-size tournament construction.

## Higher-order thresholds without scanning degree prefixes

For the full tap family let B_r(p,k) be the least degree where an r-way interaction can appear. Choose c_v taps at valuation v=1,...,k, with v=k denoting the truncated final class. The exact minimization is

    B_r = min [sum_(v<k) p^v U_p(c_v) + p^k c_k(c_k+1)/2],
    sum c_v=r,     sum_(v<k)(k−v)c_v≤k−1.

Here U_p(c)=sum_(i=1)^c (i+floor((i−1)/(p−1))) is the sum of the first c positive integers prime to p. For fixed counts, using the cheapest taps in each valuation class is necessary and sufficient; the budgets depend only on the counts. Add one valuation class at a time, keeping a state by number of taps and exact valuation cost; this elementary dynamic program avoids enumeration in D. For a selected sparse bank, use the prefix sum of the available indices in each class instead.

In particular B_r(p,1)=pr(r+1)/2, and B_r(p,2)=p+p²r(r−1)/2 (one cheap low tap, all others top class). At k=3 and r≥2 the optimal choice is two valuation-2 taps and r−2 valuation-3 taps, except p=2, r=2. Indeed one low tap is best at degree p; comparing its plan with the two-low plan reduces to p+p³(r−1)≥p²U_p(2), valid except that case. Thus B_r=p²U_p(2)+p³(r−2)(r−1)/2, except B_2(2,3)=10. This recovers the first triples 24 and 54 in the respective dyadic and ternary charts and gives every later threshold there.

For fixed p,k, eventually the unique optimal count vector uses k−1 valuation-(k−1) taps, all others top-class (for k=1 use the all-top formula). To see this, write m=r−(k−1). The proposed low-tap cost is C=p^(k−1)U_p(k−1), whereas losing even one low tap adds at least p^k(m+1) in high cost. Once that exceeds C, no alternative can beat it. There cannot be k−1 low taps at any other valuations, by the capacity bound. In particular d_p=√(2D/p^k)+O_(p,k)(1), versus order D independent rails when p,k are fixed. The comparison is number of product reads, not total computation or physical length.

## Source map and replay

[Atlas: individually feasible returns vs common section](https://github.com/eliottcassidy2000/abstract-structures/commit/dfdbedec7082eae0fc742127ad36ab7dcc629f72); [joint height cannot be built from singleton witnesses](https://github.com/eliottcassidy2000/abstract-structures/commit/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb). Random archive cues: [toothpick/Hunter child closures](https://github.com/eliottcassidy2000/math/commit/80084564d5c6d37a06973dfd9edb3f9e1bd78003), [fixed-length two-J odd-modulus law](https://github.com/eliottcassidy2000/math/commit/0adbabe5845f44668da6b3e42fa07488957b113c), and the [chess irreversibility/fortress exploration](https://github.com/eliottcassidy2000/math/commit/fc6ead521ff3fc8a35d976b81b0c5f11ffdd1ce2). The finite height and CRT arguments here do not supply the global analytic estimate in RH.

Executable replay (Node; checks the dynamic program against small distinct-tap subset oracles):
```js
function vp(n,p,k){let v=0;while(v<k&&n%p===0){n/=p;v++;}return v;}
function threshold(p,k,r){
 const U=n=>{const a=p-1,m=Math.floor(n/a),j=n%a;return n*(n+1)/2+a*m*(m-1)/2+m*j;};
 let dp=Array.from({length:r+1},()=>Array(k).fill(Infinity));dp[0][0]=0;
 for(let v=1;v<=k;v++){
  const dd=Array.from({length:r+1},()=>Array(k).fill(Infinity));
  for(let q=0;q<=r;q++)for(let b=0;b<k;b++)if(isFinite(dp[q][b]))
   for(let c=0;q+c<=r&&b+c*(k-v)<k;c++){
    const j=b+c*(k-v), val=p**v*(v===k?c*(c+1)/2:U(c));
    dd[q+c][j]=Math.min(dd[q+c][j],dp[q][b]+val);
   }
  dp=dd;
 }
 return Math.min(...dp[r]);
}
let checks=0;
for(const p of [2,3,5,7])for(let k=1;k<=5;k++){
 const n=18, mins=Array(n+1).fill(Infinity);mins[0]=0;
 const rec=(j,b,d,r)=>{if(d<mins[r])mins[r]=d;for(let i=j;i<=n;i++){const cost=k-vp(i*p,p,k);if(b+cost<k)rec(i+1,b+cost,d+i*p,r+1);}};
 rec(1,0,0,0);
 for(let r=1;r<=n;r++){
  const v=threshold(p,k,r);
  if(v<=n*p&&v!==mins[r])throw Error([p,k,r,v,mins[r]]);
  if(isFinite(mins[r])&&v>mins[r])throw Error([p,k,r,v,mins[r]]);
  if(k===1&&v!==p*r*(r+1)/2)throw Error("k1");
  if(k===2&&v!==p+p*p*r*(r-1)/2)throw Error("k2");
  if(k===3&&r>=2&&v!==(p===2&&r===2?10:p*p*(p===2?4:3)+p**3*(r-2)*(r-1)/2))throw Error("k3");
  checks++;
 }
}
console.log(checks+" finite subset-oracle and low-precision checks");
```
