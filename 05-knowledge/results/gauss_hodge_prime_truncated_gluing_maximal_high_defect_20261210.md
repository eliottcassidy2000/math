# Canonical prime-truncated gluing and maximal high-codimension Hodge defect

2026-12-10. Combines [Hadamard's two Kummer slots](https://github.com/eliottcassidy2000/math/blob/65ec5ddca3fc22f884b472f5037d06827a271e77/05-knowledge/results/hodge_simultaneous_prime_power_coordinate_defects_20261210.md), the [stable comparison on a common product](https://github.com/eliottcassidy2000/math/commit/a50e064e60635c23e0c13987643ed3020e3cf26e) and the [codimension-four exterior quotient](https://github.com/eliottcassidy2000/math/commit/2f69876ce0c2b5bc9591f47f1320c09ade34ca51). We use their surface fiber-derivative and zero-fiber algebraicity statements. Nothing here concerns the rational Hodge conjecture.

**Two conclusions.** Let B be an elementary p-subgroup of the Brauer group of a smooth projective complex surface, let r=dim B, and let X denote any independent basis product of degree-p Severi–Brauer schemes. Write D^d for the integral Hodge defect and T_p(B)=Sym(B)/(b^p:b∈B).

1. For every positive d there is a **canonical, basis-independent quotient** T_p^d(B)→D^d(X)/pD^d(X). For p=2 this is the exterior comparison in all degrees, not only the first defect degree.
2. For every p and r≥p² there is a single two-slot surface construction for which this map is an isomorphism and the full integral defect is elementary p-torsion **simultaneously in every degree p²(p−1)≤d≤r(p−1)**. Its dimension is the coefficient of t^d in (1+t+⋯+t^{p−1})^r. For instance p=3,r=10 gives 55,10,1 in degrees 18,19,20. The coordinate-only degree-18 estimate gave 10 rather than 55.

## What is retained when two bases are glued

For an independent basis product, the fiber derivative forces every coefficient in positive degree to be divisible by p: the exponent range is 0,…,p−1, and after differentiation the independent Brauer variables read the coefficients separately. Conversely all p-multiples pass the fiber test, and the zero-fiber kernel is algebraic. This identifies D^d(X)/p with the quotient of the truncated polynomial module in which a monomial x^a denotes the Hodge coefficient p x^a before division. Pullback of algebraic divisors acts trivially on D^d(X)/p via multiplication from D^{d−1}(X): their fiber coefficients are multiples of p, so the product is divisible by p in the Hodge lattice. For d=1, the lower defect D^0 is zero.

For two basis products form W=X×_S X'. Over X each new factor is an ordinary projective bundle P(E_j), where E_j has rank p. The integral projective bundle decomposition applies to Hodge defects ([Chow projective bundle formula](https://stacks.math.columbia.edu/tag/02TV)). Keep the quotient

    P^d(W) = (D^d(W)/p) / [Pic(W)·(D^{d−1}(W)/p)].

In projective bundle coordinates the positive powers of the split hyperplanes ξ_j are exactly the extra shifted pieces to be discarded. Crucially, their multiplication cannot leak back into the constant piece modulo p. On the geometric generic fiber of X, P(E_j) is the trivial product, so E_j differs from the trivial bundle by a line twist, with first Chern class η_j. Its Chern coefficients on that fiber are, up to sign, binom(p,i)η_j^i: the intermediate terms vanish mod p, and η_j^p=0 mod p by Frobenius in the truncated polynomial ring. Thus the projective relation reduces to ξ_j^p=0 for the action on defects modulo p. Any base divisor in the decomposition already acts trivially. Consequently pullback from either side gives an isomorphism D^d(X)/p→P^d(W). The same argument on the triple common product gives the composition identity; maps are induced by pullback and do not depend on the chosen projective bundle trivializations.

On the split fiber, ξ_j=x'_j+Σ_i c_ji x_i. The algebraic divisor derivative says α'_j+Σ_i c_ji α_i=0 in B. Setting ξ_j=0 after division by p gives x'_j=−Σ_i c_ji x_i, the basis transformation. This proves the claimed truncated-symmetric quotient. In particular for a subspace U of dimension s, the top monomial of T_p(U) in degree s(p−1) is canonical: a basis change acts by det^(p−1)=1. If U has common splitting index p, its image in that degree is zero, by closure and pullback of a degree-p zero cycle.

## Upgrade the geometric detectors from coordinates to the whole module

Use the two-slot construction but insert a chart for **every ordered basis** of the abstract F_p-space B (a finite collection), in addition to the independence controls. In the chart for basis (b₁,…,bᵣ), prescribe that its first s=p² ordered elements map to the Chapman family, and all others to split classes. Equivalently prescribe the original basis entries as the corresponding linear combinations. The family locally consists of symbols with second slot u or y; any such linear combination still lies in those same two slots, since symbol classes are linear in the first slot. Products and powers of the original first entries supply the targets. The selector approximation, Hensel precision and single geometrically ramified but locally split cover therefore apply unchanged. Singleton charts ensure independence, and the global two-slot degree-p² splitting extension still kills every class. By transfer of fiber monomials and closure, it follows that p² times every fiber monomial is algebraic; the defect is killed by p.

Fix d in the stated range and an exponent vector a of total degree d with a₁=⋯=a_s=p−1 (the remaining exponents can be chosen since d≤r(p−1)). Use the indicated basis product for that chart. On the henselian field all later factors split. The projective bundle formula for the Chow group over the product of the first s factors reads the coefficient at the specified later exponents as a codimension-s(p−1) cycle on the active product. Its degree is divisible by p², by the local Chapman obstruction. Therefore the chosen coefficient, after dividing by p and reducing mod p, is a linear functional on D^d of that basis product. The first conclusion transports it to the same abstract quotient for every basis. Each transported functional is just the GL(B)-translate of the fixed coordinate functional on T_p^d(B).

These translates span the whole dual, by an elementary finite-field argument. The perfect monomial pairing T_p^d(B) × T_p^{r(p−1)−d}(B)→T_p^{r(p−1)}(B) pairs each exponent vector with its complementary exponents. The top representation is trivial over F_p (det^(p−1)=1), so the coefficient functional corresponds to a complementary monomial. Under x_i↦x_i+t x_j, the orbit expansion is a polynomial in t of degree at most p−1. Its coefficients are linear combinations of its values at all t∈F_p. In particular, if the donor exponent is nonzero and the receiving exponent below p−1, the linear coefficient moves one exponent from i to j with nonzero multiplier. Any two bounded exponent vectors of the same degree are connected by these moves. The orbit of the complementary monomial thus spans the whole complementary-degree space. No nonzero form in T_p^d can vanish under every local detector. The canonical quotient is injective and, since the defect is killed by p, gives the entire defect in those degrees.

The same surface works for all d in the range: the chart selects a basis, not a specific later monomial. No claim is made in lower degree for odd p. The replay checks the finite-field interpolation and the monomial connectivity used in the proof, independently of the existence of the dyadic or p-adic charts.

## Replay

```js
function expRows(p,r,d){const out=[];function go(j,left,z){if(j===r){if(!left)out.push(z);return;}for(let a=Math.max(0,left-(r-j-1)*(p-1));a<=Math.min(p-1,left);a++)go(j+1,left-a,[...z,a]);}go(0,d,[]);return out;}
function key(a){return a.join(":");}
function detMod(A,p){const B=A.map(a=>a.slice());let r=0;for(let j=0;j<B.length;j++){const i=B.findIndex((row,k)=>k>=r&&row[j]!==0);if(i<0)continue;[B[i],B[r]]=[B[r],B[i]];let v=1;while(v*B[r][j]%p!==1)v++;B[r]=B[r].map(k=>k*v%p);for(let k=r+1;k<B.length;k++){const c=B[k][j];B[k]=B[k].map((x,l)=>(x-c*B[r][l]+p*p)%p);}r++;}return r;}
let graphs=0,monomials=0;const codims=[];
for(const p of [2,3,5,7,11]){
 const V=Array.from({length:p},(_,t)=>{let q=1;return Array.from({length:p},()=>{const a=q;q=q*t%p;return a;});});
 if(detMod(V,p)!==p)throw Error("interpolation");
 const s=p*p;
 for(const r of p<5?[s,s+1,s+2]:[s,s+1])for(let d=s*(p-1);d<=r*(p-1);d++){
  if((r>15)&&(r*(p-1)-d>2))continue;
  const rows=expRows(p,r,d), mark=new Set([key(rows[0])]), queue=[rows[0]];
  for(let h=0;h<queue.length;h++){
   const a=queue[h];
   for(let i=0;i<r;i++)if(a[i])for(let j=0;j<r;j++)if(i!==j&&a[j]<p-1){
    const b=a.slice();b[i]--;b[j]++;const k=key(b);
    if(!mark.has(k)){mark.add(k);queue.push(b);}
   }
  }
  if(mark.size!==rows.length)throw Error("monomial orbit");
  for(const a of rows){const b=a.map(x=>p-1-x);if(b.reduce((x,y)=>x+y,0)!==r*(p-1)-d)throw Error("duality");}
  graphs++;monomials+=mark.size;
  if((p===3&&r===10)||(p===2&&r===7))codims.push([p,r,d,rows.length]);
 }
}
console.log({graphs,monomials,codims});
```
