# The Petersen critical order has a one-digit gluing defect

2026-12-11. The [level-11 Petersen critical tower](riemann_petersen_frobenius_tower_critical_group_5primary_20261211.md) has abstract 5-primary groups (Z/5^k Z)^3. Keeping the Frobenius phase shift T gives more: their limit is a nonsplit residue gluing of a scalar branch and a ramified quadratic branch. Normalization has the same ranks and the same abstract finite-level sizes, but a different shift and different finite returns. Even the isolated rank-two graph branch is distinguishable from the level-11 elliptic Tate module in its pentagonal sector.

## The order and the unglued lookalike

Keep u=T−1, σ the root of 7+s−s² with σ≡2 mod 5, and c=2−σ. The critical limit acting by phase shift is
B=Z₅[u]/(u Q(u)), with Q(u)=u²+cu+c.
The relation for c is 5+3c−c²=0. Hence v₅(c)=1 and c/5≡3 mod 5. The quadratic is Eisenstein, and its discriminant c(c−4) has valuation one and unit class 3 modulo 5. If π is its root, O=Z₅[π] is the ring of integers in the ramified field Q₅(√15), not Q₅(√5). To see directly that it is the full ring of integers, write any field element as a+bπ with a,b in Q₅. Its two terms have distinct valuation parity (integer versus half-integer), so nonnegative valuation requires both coefficients integral.

Send a polynomial f(u) to (f(0),f(π)). It vanishes on both branches precisely when it is a multiple of uQ. The image is exactly
B = { (a,b) ∈ Z₅ × O : a mod 5 = b mod π }.
Indeed the difference b−a must lie in πO, and every element of πO comes from a polynomial divisible by u. Thus the normalization is Z₅×O, the index is five and the conductor is 5Z₅×πO. The conductor description follows by multiplying separately by the two coordinate idempotents. Multiplication by T is the scalar 1 on the first branch and 1+π on the second.

This gives a bare graph analogue of the [toric valuation-blindness example](kaczynski_habiro_non_normal_diagonal_pairing_valuation_blindness_20261211.md): the candidate (1,−1) has valuation zero on both normalized branches and its square (1,1) belongs to B, but the candidate does not belong to B. The extra test is equality of residues in F₅. The graph order is not the toric pairing ideal; the common phenomenon is a gluing condition not visible to the branch valuations.

Reducing the inclusion modulo 5^k yields, for all k≥1, an exact sequence
0 → F₅ → B/5^k B → (Z₅×O)/5^k(Z₅×O) → F₅ → 0.
The last term is residue disagreement. The first comes from 5^k(1,0), represented in B/5^k by a unit times 5^(k−1)u², since (1,0)=Q(u)/c in the rational algebra. The original and normalized finite groups have size 5^(3k) but are not isomorphic as shift modules: modulo five, T−1 has one Jordan chain of length three on B, versus lengths one and two on the normalization.

## Exact shift orbits on all critical points

For every n≥1, T^n−1=5^s u times a unit of B, where s=v₅(n). For n=5^s this follows from the binomial computation in the critical tower, including s=0 where the factor is just u. Raising further by a number prime to five gives a geometric sum whose constant term is a unit, hence a unit in B. Multiplication by u on (1,u,u²) has image uB a free rank-two direct summand; its first two columns already give its saturated image.

Therefore the number of fixed critical points under T^n at depth k is 5^(k+2 min(s,k)). All cycle lengths are powers of five. There are 5^k fixed points and, for 1≤j≤k, exactly
(5^(k+2j)−5^(k+2j−2))/5^j = 24·5^(k+j−2)
cycles of length 5^j. By contrast, on the normalized module the fixed-point count for T^n is 5^(k+min(2k,2s+1)): in O the uniformizer valuation of (1+π)^n−1 is 2s+1, by restricting the same binomial unit. So normalizing changes actual dynamics even where it leaves abstract group sizes intact.

## Rank-two graph branch versus the level-11 Tate lines

The unique rational quadratic branch in the critical module has saturated lattice uB, identified with O by multiplication by u. On this rank-two lattice the shift has trace σ and determinant one, and v₅(σ²−4)=1. Its reduction is a nonscalar unipotent. Apply the [all-depth projective orbit law](riemann_level11_crystalline_golden_defect_etale_all_depth_pentagon_20261211.md): in the mod-5 moving fiber it has a single 5^k-cycle at depth k, **just like** the elliptic étale pentagon. In the originally fixed fiber the discriminant valuation one makes every lift have defect exactly one (the discriminant minus a square is of valuation one when the square is divisible by 25). The whole fixed fiber is therefore one 5^(k−1)-cycle, with no fixed points once k≥2.

The actual level-11 T₅E in the pentagonal sector has discriminant divisible by 25 because its mod-25 frame is triangular and the two diagonal entries agree mod 5. At depth two it has **five fixed** lifts of its fixed direction, rather than a five-cycle. This provides a finite incompatibility even after throwing away the extra scalar graph branch. A global construction cannot identify the two marked integral shift operators merely because both carry the same five moving axes and the same lifted long cycle. It does not constrain every possible absolute-shtuka construction.

## Replay

Directly enumerates every critical point at k=1,2,3, checks the cycle counts and tests the image index of the normalization map using the basis (1,π) on its second branch.

```js
const md=(a,m)=>(a%m+m)%m;
function audit(k){
 const m=5**k, c=Array.from({length:m/5},(_,j)=>5*j).find(c=>md(5+3*c-c*c,m)===0);
 if(c===undefined)throw Error('root');
 const decode=x=>[x%m,Math.floor(x/m)%m,Math.floor(x/(m*m))];
 const act=x=>{
  const [a,b,d]=decode(x);
  return a+m*md(a+b-c*d,m)+m*m*md(b+(1-c)*d,m);
 };
 const seen=new Uint8Array(m**3), counts=Array(k+1).fill(0);
 for(let x=0;x<m**3;x++)if(!seen[x]){
  let y=x,L=0;do{seen[y]=1;y=act(y);L++}while(y!==x);
  let d=0;while(L%5===0){L/=5;d++}
  if(L!==1||d>k)throw Error('length');
  counts[d]++;
 }
 for(let s=0,F=0;s<=k;s++){
  F+=5**s*counts[s];
  if(F!==5**(k+2*s))throw Error('fixed count '+[k,s]);
 }
 function norm(x){
  const [a,b,d]=decode(x);
  return a+m*md(a-c*d,m)+m*m*md(b-c*d,m);
 }
 const img=new Set();
 for(let x=0;x<m**3;x++)img.add(norm(x));
 if(img.size!==m**3/5)throw Error('index');
 return {k,c,counts};
}
console.log([1,2,3].map(audit));
```
