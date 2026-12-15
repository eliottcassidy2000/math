# The first height-two torsion deficits are counted by reflection matchings

In the [marked binary torsion monoid](https://github.com/eliottcassidy2000/math/blob/cda682961b792fe27cfe133929d66a2a3c4998d6/research/marked-smith-noncoprime-binary-torsion-semigroup.md), quotient first by the actual height-zero subgroup of size s. Write d=g/s for the remaining cyclic size, and work in N × Z/d with only zero at height zero. The defect in the original order is s times the quotient genus. The [complement-pair bound](https://github.com/eliottcassidy2000/math/blob/a353f0f5b109c459e137d943b07395423a768e8b/research/marked-smith-noncoprime-binary-areas-torsion-semigroups.md) implies that at genus <2d all heights at least three are full.

## Exact first two layers beyond the height-one model

Write A for present height-one residues and B for missing height-two residues; let R_i be the mandatory residues at height i from the marked step generators. The complete criterion in this two-height sector is
```
R_1 ⊆ A,    B ⊆ (Z/d) \ ((A+A) ∪ R_2),
genus = 2d−1−|A|+|B|.
```
All other positive-height sums already land in full levels. In particular the generating polynomial for this sector is
```
∑_(A ⊇ R_1) z^(2d−1−|A|) (1+z)^(d−|(A+A) ∪ R_2|).
```
Its coefficients below 2d are the full genus coefficients, and restricting to B nonempty is done by subtracting the term with B empty for each A.

If t belongs to B, A cannot contain a fixed point or both endpoints of an edge of x↦t−x. Put m=floor(d/2). Then |A|<=m, and the first possible new genus is H=d+ceil(d/2). At H there is exactly one missing target t and A chooses one endpoint of each of m two-cycles. When d is even, t must be odd; when d is odd, its unique fixed residue is excluded. To include the marks, discard t in R_2 and reject any matching in which a forced residue is fixed or two forced residues share an edge. If r of the m edges carry a mandatory endpoint, the contribution is 2^(m−r) for that t. This is exact even when the generator marks rule out the entire first layer.

Suppose both generating heights are at least three, so R_1=R_2=∅. The count of monoids with an actual height-two hole at genus H is d·2^m for odd d and m·2^m for even d. At H+1 the one-target contribution is d m·2^(m−1) for odd d or m(m+1)·2^(m−1) for even d. Indeed either omit one reflection edge from a maximal transversal, or, for even d and even t, use all m−1 surviving edges after discarding its two fixed points.

For the two-target contribution at H+1, say the targets are t and u. Each must admit a maximal transversal. The product of the two reflections is rotation by u−t. Write G=gcd(d,u−t).
- For even d, both t,u must be odd. The G rotation orbits pair up under reflection, giving G/2 disjoint even cycles. Each offers two alternating maximum independent sets, giving 2^(G/2).
- For odd d, there is one self-paired rotation orbit, yielding an odd path between the two reflection-fixed points. Both endpoints are forbidden. The remaining odd path has a unique maximum independent set. Its other (G−1)/2 components are even cycles with two choices each, giving 2^((G−1)/2).

Sum over unordered eligible target pairs. Equivalently this term is (d/2)∑_(e|d,e>1) φ(e)2^((d/e−1)/2) for odd d, or (m/2)∑_(e|m,e>1) φ(e)2^(m/e) for even d. The reflection construction preserves each forbidden mark separately. In the marked two-target case apply the same path/cycle count with forced vertices, rather than treating a protected generator as an unmarked site.

For example d=7 gives 56 and 105 height-two monoids at genera 11 and 12. At d=8 the counts are 64 and 176 at genera 12 and 13. To recover **total** genus counts at those levels add the sets with only height-one holes (a binomial term when it fits); when the genus is below 2d no other layer can intervene. The same reflection graphs explain why a residue conflict like the [fixed-comparison tournament seam](https://github.com/eliottcassidy2000/math/blob/43d8bda5cf5725a71261df845b5f7c843141b6d1/research/gilbreath-moving-hole-near-sharp-cut-verifier.md) can often be counted on a graph rather than tracked by independent marginal counts. No claim about the actual Lean quotient is made.

```js

const pop=x=>{let s=0;while(x){s++;x&=x-1;}return s;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d=2;d<=11;d++){
 const m=d>>1,full=(1<<d)-1,H=d+Math.ceil(d/2),counts=[0,0];
 for(let A=0;A<=full;A++){
  const gs=2*d-1-pop(A);let sum=0;
  for(let i=0;i<d;i++)if(A>>i&1)for(let j=0;j<d;j++)if(A>>j&1)sum|=1<<((i+j)%d);
  const r=pop(full^sum);
  for(let k=1;k<=2;k++)if(gs+k===H||gs+k===H+1)counts[gs+k-H]+=k===1?r:r*(r-1)/2;
 }
 let first=(d%2?d:m)*2**m,second=(d%2?d*m:m*(m+1))*2**(m-1);
 for(let t=0;t<d;t++)for(let u=t+1;u<d;u++){
  if(!(d%2)&&(!(t%2)||!(u%2)))continue;
  const g=gcd(d,u-t);second+=2**(d%2?(g-1)/2:g/2);
 }
 if(String(counts)!==String([first,second]))throw Error([d,counts,first,second]);
 console.log([d,H,first,second]);
}

```
