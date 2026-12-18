# Which fixed first-binary Witt banks can attain their register rank?

The [fixed-bank distinction](https://github.com/eliottcassidy2000/math/blob/6ebe74cf3c45d3a0d18cdfdcc23db74570afd2ca/research/witt-first-binary-fixed-bank-separable-rank-gap.md) gives two-name examples and finite-field multiplication banks. The classification in any dimension is an exact commuting-pencil test.

Let V,W have dimension d over a field K of characteristic two. A normalized first-digit bank is a symmetric bilinear tensor μ:V×V→W with μ(e_i,e_i)=w_i on chosen bases. This ensures μ(x,x)=(x_i²)_i, which vanishes only at zero over **every** field extension. Choosing arbitrary old mixed reads on degree two realizes every such μ; all other entries of the full bank are irrelevant to this degree block.

Write B_i for its symmetric slice matrices. There is always an invertible slice B_0: in det(Σλ_i B_i) the identity permutation contributes ∏λ_i. Non-involutions cancel in inverse pairs in characteristic two. A nonidentity involution has at least one squared off-diagonal entry, so each of its monomials has fewer than d distinct variables. The top squarefree coefficient therefore survives even as a Boolean function. Choose B_0 at one of the Boolean inputs where the determinant is nonzero. Define T_i=B_0^(-1)B_i.

**Criterion.** A d-product formula exists after some field extension iff all T_i commute. In the commuting case they span a d-dimensional finite étale K-algebra A. Over an extension F the unchanged bank uses d products iff A⊗F splits as F^d. In the noncommuting case the rank exceeds d even over an algebraic closure.

### Proof

The square normalization gives d independent slices, and both input flattenings have rank d. A d-term decomposition forces the input frames invertible; the invertible B_0 then has no zero diagonal coefficient in those frames. Multiplying by its inverse shows all T_i diagonal in one similarity frame, hence commuting. Conversely assume commuting and generate a unital algebra A from the T_i. Its elements are all self-adjoint for B_0, since the generators commute and are self-adjoint. Over any extension, if C∈A and C²=0, then
```
B_i(Cx,Cx) = B_0(T_i Cx,Cx) = B_0(T_i C²x,x) = 0
```
for every i and x. The square normalization forces Cx=0 for every x, hence C=0. Any nonzero nilpotent would supply a nonzero square-zero power, so A is reduced over the algebraic closure and therefore finite étale. There it is simultaneously diagonal, so has dimension at most d; the independent T_i already give dimension d. Over a splitting field diagonalizing the T_i also gives a d-product formula for the original slices (multiply the left input frame back by B_0). Conversely a d-product formula makes the d-dimensional A the full diagonal algebra in its similarity frame. This also proves that the criterion and splitting field do not depend on the invertible slice chosen.

### Counts over F_q, q a power of two

Fix φ(x)=(x_i²)_i as the semilinear identification V→W. A commutative étale algebra structure A on the underlying V yields μ(x,y)=φ(Frob_A^(-1)(xy)), where Frob_A is the semilinear squaring map. This is bilinear, normalized and commuting. Every commuting bank arises this way: A acts faithfully on V and dim A=dim V, so the module has one copy of each field factor and admits a cyclic vector v. Write x=av,y=bv in the resulting regular coordinates. Self-adjointness gives μ(av,bv)=μ(abv,v), and setting x=y shows that the output map z↦μ(z,v) is φ composed with inverse algebra Frobenius. The multiplication operators of the recovered algebra structure are exactly A, independently of v. Each cyclic vector (one per unit in A) gives one structure by specifying its unit, and these are all the structures giving that bank. Thus the count of normalized commuting banks of a given étale type is
```
|GL_d(F_q)| / ( |Aut_Fq(A)| · |A^×| ).
```
For d=3 over F₂ the eight field-type banks need F₈, 28 of type F₂×F₄ need F₄, and 28 split already. The other 448 of 512 have no rank-three formula over any extension. A simple noncommuting example has μ(e_1,e_2)=w_3 and the other off-diagonal reads zero. Normalize by the third slice; the first two become opposite elementary matrices. Its rank is precisely four (three squares plus the one product on the sum of the first two inputs, with output coefficients adjusted).

```js

const n=3;
function add(a,b){return a.map((x,i)=>x^b[i]);}
function mm(A,B){return A.map(row=>B.reduce((s,b,j)=>s^((row>>j&1)?b:0),0));}
function inv(A){const T=A.map((x,i)=>x|(1<<(n+i)));for(let j=0;j<n;j++){let k=T.findIndex((x,i)=>i>=j&&(x>>j&1));if(k<0)return;[T[k],T[j]]=[T[j],T[k]];for(let i=0;i<n;i++)if(i!==j&&(T[i]>>j&1))T[i]^=T[j];}return T.map(x=>x>>n);}
function sum(M,c){let A=[0,0,0];for(let i=0;i<n;i++)if(c>>i&1)A=add(A,M[i]);return A;}
function same(A,B){return A.every((x,i)=>x===B[i]);}
const hist={};let non=null;
for(let p=0;p<512;p++){
 const M=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>+(i===j)<<j));
 [[0,1],[0,2],[1,2]].forEach(([x,y],q)=>{for(let i=0;i<3;i++)if(p>>(3*q+i)&1){M[i][x]^=1<<y;M[i][y]^=1<<x;}});
 let U;for(let c=1;c<8&&!U;c++)U=inv(sum(M,c));if(!U)throw Error("none");
 const N=M.map(m=>mm(U,m));let key="noncommuting";
 if(N.every(A=>N.every(B=>same(mm(A,B),mm(B,A))))){
  let n=0;for(let c=0;c<8;c++){let X=sum(N,c);n+=same(mm(X,X),X);}
  key=String(n);
 }else if(non===null)non=p;
 hist[key]=(hist[key]??0)+1;
}

if(JSON.stringify(hist)!=='{"2":8,"4":28,"8":28,"noncommuting":448}') throw Error("count");
```

This picks out the spectral part of a fixed bank without conflating it with the [one-leg Eggert minimum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6fd79e44453671a42ca064c118c5c0bc3b73cf07/sources/hardy-witt-unrestricted-joint-carry-eggert-socle-reduction.md). The [older Paley–Golay archive](https://github.com/eliottcassidy2000/math/blob/3a472a4ef8db787803c7fb6d58ff18199ad336e2/05-knowledge/results/fermat_golay_midpoint_caps_paley_secant_rule_20261212.md) records a different situation where keeping named incidence recovers an exact relative action. Here we keep named slices, check all commutators, and then ask about separable splitting, not whether one can change the correction after an inseparable extension. This concerns the first binary finite bank, not a witness extracted from Lean.

## Exact bridge to the three-coordinate binary corner

Over F₂ at d=3, the *formal* determinant cubic is a bijection from the 512 normalized banks to the 512 homogeneous cubics with xyz coefficient one. Indeed, for off-diagonal slice forms a_ij(λ),
```
det B(λ) = λ₁λ₂λ₃ + λ₁a₂₃(λ)² + λ₂a₁₃(λ)² + λ₃a₁₂(λ)².
```
The nine adjustable bits give nine distinct degree-three monomials, one per noncentral coefficient, because every noncentral cubic monomial has a unique odd coordinate. For commuting banks the determinant is the norm of the étale pencil algebra in linear coordinates. It therefore factors into three independent linear forms over a separable splitting field, with Frobenius permutation exactly that of the field factors. Independently, the [binary cubic corner classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7573c2bbe0ee3ecc7b188278ffc992601a8a0449/sources/witt-binary-cubic-corner-equality-and-descent.md) counts exactly 64 such cubics. Our determinant map matches the complete minimum-corner list with the complete rank-three-after-extension list, including splitting types, not merely their common total. This correspondence is for the formal determinant with the three labels, not for determinant values sampled on the Boolean cube.
