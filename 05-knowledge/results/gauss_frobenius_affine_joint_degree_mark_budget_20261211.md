# Joint degree of stable affine marks: one fewer probe than in the linear problem

This combines the [sharp linear projective threshold](gauss_frobenius_full_degree_projective_threshold_20261211.md), [Fermat's primary probe refinement](fermat_frobenius_full_degree_primary_probe_budget_20261211.md), and [Euler's affine rank-two counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796979007819129). In an affine chart the marked equation itself occupies one place in the blocking arrangement. The resulting threshold applies to tuples that generate the field jointly, even when no individual point has full degree.

Let q=Q^j, where F_Q is the fixed field of the stride on scalars, and let A be a stride-stable affine F_q-subspace of K=F_(q^m). Assume A is contained in no proper F_q-subfield of K. Choose s≥1. If the number R of prime divisors of m is less than

$$
[js+1]_Q-1=Q+Q^2+\cdots+Q^{js},
$$

then some s points of A jointly generate K over F_q. The bound is sharp for every Q,j,s, even with an identity linear return. Distinct counts may instead use just the maximal nonredundant subfield intersections in the homogenized space. For a linear space the corresponding threshold is [js+1]_Q, with no subtraction.

## Exact geometric reading

If A does not contain 0, write A={x∈W:λ(x)=1} with W its F_q-linear span. The stride is semilinear on W, leaves A stable, and satisfies λσ=σλ on scalars. As in the linear case let U=σ^j, and twist by a polynomial unit b(U) of scalar norm U. Choose b(1)=1: the residue at X−1 already has norm one and can be rescaled by its inverse before lifting. Then λ b(U)=λ and the twist preserves A as well as W and all subfields. Descent gives an F_Q-space V, an F_Q-form λ on V, and probe subspaces H_i obtained from W intersected with the maximal proper subfields.

Use a scalar basis starting with 1. The j coefficient columns of a point of A have λ-profile (1,0,…,0). Let t be the smallest dimension of a subspace L⊂V that lies in none of the H_i and is not contained in ker λ. The exact least number of field-generating points from A is ceil(t/j).

Indeed the columns of s points span such an L exactly when the generated field is full. Conversely, for any such L of dimension at most js, choose a basis with one vector of λ-value 1 and the others in ker λ. Put the affine basis vector into the first column of each of the s blocks. The remaining basis vectors can be inserted into the other js−1 slots, adding them to a copy of the affine vector in a first slot when necessary. This preserves every λ-profile, and the column span is L. If A is linear, use all coefficient slots freely and omit the extra kernel condition.

Each hyperplane of a minimum-dimensional L is the intersection with at least one of the H_i or with ker λ. Distinct hyperplanes need distinct members of this enlarged list. So t≥js+1 forces R+1≥[js+1]_Q. The same proof with no kernel yields the linear statement.

## Equality with actual subfields, and exact tuple count

For any t≥2, put V0=F_Q^t and fix a nonzero form λ. Choose one rational prime ℓ_i coprime to j for each projective dual direction f_i other than λ, and let m=∏ℓ_i. Write Q=p^g and take e=gm. Choose α_i of degree ℓ_i over F_q in F_(Q^(ℓ_i)); the stride fixes each α_i. Map v↦Σ_i f_i(v)α_i and restrict to λ(v)=1 over F_q. The map is injective: every i-th coefficient is detected by whether the image lies in the maximal proper subfield missing ℓ_i, and the f_i span the dual. The resulting chart is stable, does not contain zero, and escapes every proper subfield individually.

For a tuple to generate, its descended columns have to span V0. Every proper column span lies in a hyperplane, and it cannot lie in ker λ because of the affine coordinate. Hence this construction requires exactly ceil(t/j) points. At t=js+1 it shows failure precisely at the stated threshold.

More generally, on this equality family the exact number of ordered z-tuples generating jointly is zero if jz<t and otherwise

$$
Q^{t-1}\prod_{i=0}^{t-2}(Q^{jz-1}-Q^i).
$$

Choose the first affine column freely (Q^(t−1) options), then subtract it from the other first columns of each scalar block. The remaining jz−1 columns are arbitrary vectors of ker λ and have to span that (t−1)-dimensional space, giving the product. This also proves the formula when repeated points are allowed; at the minimum number of points generating tuples cannot have a redundant repeated entry.

The statements concern joint field degree, not multiplicative primitivity, and not the Frobenius first clock or the count of full-degree individual marks.

## Replay

The exact code checks 11,850 tuples across 11 sharp-cover parameter sets, with the affine equation and all projective directions except its kernel.

```js
function* vs(Q,d){
 for(let x=0;x<Q**d;x++){let y=x;yield Array.from({length:d},()=>{const v=y%Q;y=Math.floor(y/Q);return v})}
}
function dot(a,b,Q){return a.reduce((s,v,i)=>s+v*b[i],0)%Q}
let tests=0;
for(const [Q,t,j,z] of [[2,2,1,1],[2,2,1,2],[2,3,1,2],[2,3,1,3],[2,3,2,1],[2,3,2,2],[2,4,2,2],[3,3,1,3],[3,3,2,1],[3,3,2,2],[5,2,1,2]]){
 const forms=[...vs(Q,t)].filter(a=>a.find(x=>x!==0)===1).filter(a=>a.slice(1).some(Boolean));
 if(forms.length!==(Q**t-1)/(Q-1)-1)throw Error("forms");
 let hit=0;
 for(const u of vs(Q,(t-1)*j*z)){
  const cols=Array.from({length:j*z},(_,i)=>[Number(i%j===0),...u.slice(i*(t-1),(i+1)*(t-1))]);
  if(forms.every(a=>cols.some(c=>dot(a,c,Q)!==0)))hit++;
  tests++;
 }
 let pred=Q**(t-1);for(let a=0;a<t-1;a++)pred*=Q**(j*z-1)-Q**a;
 if(hit!==pred)throw Error(JSON.stringify({Q,t,j,z,hit,pred}));
}
console.log({tests});
```
