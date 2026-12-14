# The Fano common-frame obstruction is a rank defect of two marked returns

**Proved, finite Artin model.** Fix q=p^f, d≥3, and the projective point and hyperplane permutation modules for GL_d(F_q). Use the same commuting marked returns as the [point–hyperplane seam](https://github.com/eliottcassidy2000/math/blob/21462a9cecfecc51a1362d72518343dd40ee5e66/research/fermat_clipped_divisor_fano_frobenius_integral_seam_20261214.md): u=I+E₁₂ and v=I+E₁₃. Put S=P_u−I, T=P_v−I, over a coefficient field of characteristic p. Then
```
rank_Y(ST) − rank_X(ST) = (p−1)q^(d−2)/p.
```
In the Fano case over F₂, every F₂-linear combination of I,S,T has the same rank on both carriers, but ST has ranks 0 and 1. Over any larger field of characteristic two, a linear combination αS+βT already distinguishes as soon as α/β∉F₂. For odd p, the rank of S+T on points exceeds its rank on hyperplanes by (p−2)q^(d−2)/p. The observation is matrix-algebraic: it needs a coefficient field and two jointly transported returns, but does not need a copying tensor. Over coefficient characteristic other than p, or if the returns are separately unmarked, the stated separator is unavailable. This is not an absolute-shtuka construction or an unframed prime statistic.

## Exact restriction to the two-return subgroup

Let H=⟨u,v⟩≅F_p². Write k for the coefficient field and K=k[H]≅k[s,t]/(s^p,t^p), with s,t the two augmentation generators. Set
```
U = q^(d−2)/p,   F = (q^(d−2)−1)/(q−1),
B = q^(d−2)(q−p)/p².
```
As k[H]-modules the restrictions are
```
X ≅ k^F ⊕ K^B ⊕ U copies of each k[H/L] (L ranges over the p+1 lines of H),
Y ≅ k^(F+pU) ⊕ K^(B+U).
```
For X, a point with x₂=x₃=0 is fixed. Otherwise fix the projective coordinates other than x₁ and classify by the F_p-span of (x₂,x₃). For span dimension one, normalize x₂=1 (or x₃=1 for the infinite slope): each F_p slope has q^(d−3) choices of the remaining coordinates and q/p translations classes for x₁. This gives U orbits per line stabilizer. For span dimension two, normalize x₂=1 and choose x₃∉F_p; x₁ runs in translation classes of size p². There are B free orbits. For Y, covectors with y₁=0 are fixed; every remaining covector can be normalized to y₁=1 and then the two translated coordinates give free H-orbits. There are q^(d−1)/p²=B+U such orbits. These counts are simultaneous, not derived from individual trace spectra.

For any monomial S^a T^b with 1≤a,b<p, subtract the common regular summands. On the extra regular summands of Y its rank per copy is (p−a)(p−b). On any cyclic orbit module of X the action maps
```
s ↦ (1+z)^r−1,   t ↦ (1+z)^s−1   in k[z]/(z^p),
```
with (r,s) a direction for the quotient. The two axis directions give zero. The other p−1 directions have leading order a+b, so the rank per copy sums to (p−1) max(p−a−b,0). This proves the ST formula and gives ranks of every positive power of ST, hence its full nilpotent Jordan type. For a pure power of either return difference the ranks agree.

## Minimum polynomial degree for the rank separator

On the regular summand K, any nonzero αs+βt has rank p(p−1), since an invertible linear change of the generators preserves (s^p,t^p) in characteristic p. On each cyclic quotient only the single direction αr+βs=0 can cancel the linear term. If the coefficient ratio is not in F_p there is no canceled direction, so the sum over quotients exceeds the regular rank by p−1. If one coefficient is zero, or α+β=0, the canceled direction gives the zero operator and the other p directions all give rank p−1: there is no rank gap. With both coefficients nonzero in F_p-ratio and α+β≠0, normalize the canceled direction to (1,b) with b≠0,1. In odd characteristic the quadratic term βb(b−1)/2 is nonzero. The canceled quotient contributes rank p−2, giving the stated gap. For F₂ the nonzero possibilities are S,T,S+T only, all of equal paired rank. A nonzero constant term makes each combination invertible, since the augmentation ideal of k[H] is nilpotent. So total degree two is optimal over F₂.

Even though the total dimensions of the first augmentation images SX+TX and SY+TY agree (both laws have the same number of H-orbits), the **second** image from (S,T)² differs by U(p−1). The regular block has p²−3 monomials of total degree at least two, whereas the p+1 cyclic blocks contribute (p+1)(p−2). This gives a filtration version independent of choosing the monomial ST.

The [same-index tensor seam](https://github.com/eliottcassidy2000/math/blob/ea5cf3603053c40de8f46f1e3ff0568fbd0ccbcf/research/fermat_projective_same_index_tensor_seam_principal_angles_20261214.md) retains a basis-copying map even in real characteristic. The present observer drops that map but instead takes rank after reduction at the coefficient prime p; it sees the nonsemisimple module. A single cyclic operator still has the same cycle type and hence the same modular Jordan data on both carriers. The point of comparison is which extra datum survives, not a claim that the two observers are equivalent.

## Exact base replay

The replay below returns the ranks of (S+T,S−T,ST) on points and hyperplanes over F_p, for p=2,3,5,7 and d=3:
```js
const mod=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let a=1;a<p;a++)if(mod(a*x,p)===1)return a;throw Error('zero');};
function rank(A,p){
 A=A.map(r=>r.map(x=>mod(x,p)));let k=0;
 for(let j=0;j<A[0].length&&k<A.length;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)continue;
  [A[i],A[k]]=[A[k],A[i]];const b=inv(A[k][j],p);
  A[k]=A[k].map(x=>mod(b*x,p));
  for(i=k+1;i<A.length;i++)if(A[i][j]){const b=A[i][j];A[i]=A[i].map((x,l)=>mod(x-b*A[k][l],p));}
  k++;
 }return k;
}
const rows=[];
for(const p of [2,3,5,7]){
 const V=[];
 for(let i=0;i<3;i++)for(let j=0;j<p**(2-i);j++){
  const x=Array(3).fill(0);x[i]=1;for(let k=i+1;k<3;k++)x[k]=Math.floor(j/p**(k-i-1))%p;V.push(x);
 }
 const key=x=>{const a=inv(x.find(z=>z!==0),p);return x.map(z=>mod(a*z,p)).join(',');};
 const I=new Map(V.map((x,i)=>[key(x),i]));
 const ops=(dual,j)=>V.map(x=>{
  let y=[...x];if(dual)y[j]=mod(y[j]-x[0],p);else y[0]=mod(y[0]+x[j],p);return I.get(key(y));
 });
 const rec=[];
 for(const dual of [false,true]){
  const s=ops(dual,1),t=ops(dual,2),N=V.length;
  const R=(coef,prod)=>rank(V.map((_,i)=>V.map((_,j)=>prod?
    +(i===s[t[j]])- +(i===s[j])- +(i===t[j])+ +(i===j):
    coef[0]*(+(i===s[j])- +(i===j))+coef[1]*(+(i===t[j])- +(i===j)))),p);
  const a=R([1,1],false),b=R([1,-1],false),c=R(null,true);
  if(a!==(p*(p-1)+(!dual&&p>2?p-2:0))||b!==p*(p-1)||
      c!==(dual?(p-1)**2:(p-1)*Math.max(p-2,0)))throw Error([p,dual,a,b,c]);
  rec.push([a,b,c]);
 }
 rows.push([p,...rec]);
}
return rows;
```
