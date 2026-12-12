# Two hidden bits force a five-eighths ceiling on signed-square multiplication

2026-12-12. **Proved:** at every intrinsic precision 2^k with k≥3, a set-theoretic section of the visible unit group multiplies correctly on at most 5/8 of all ordered pairs. The bound is sharp on an individual two-bit cell with independent boundary gauges, not claimed sharp for a single global section. At k=2 the same argument with the surviving upper-entry involution gives the weaker ceiling 3/4. At k=1 the unit group does split.

This is a quantitative continuation of [the hidden-square obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797049850206079) and the [two-bit relay](hadamard_signed_square_all_depth_two_bit_relay_20261212.md). The one-bit comparison is [Lagrange's 3/4 theorem for norm sections](lagrange_sunrise_dyadic_norm_section_sharp_pair_defect_20261212.md); here there are two detected characters at once, as well as their sum. See also [Lagrange's parallel conjugated-toggle proof](lagrange_sunrise_signed_relay_two_bit_agreement_ceiling_20261212.md); the normal-packet argument below packages the entire last digit and isolates the general rank-m ceiling.

## Normal last-digit packet

Write I for the order of matrices [[a,2b],[c,d]] over Z₂, and R for the suborder where a=d and b=c modulo 2. Put δ(X)=(a−d,b−c) modulo 2. Let G be the units of R/2^k I and E the units of R/2^k R. The natural quotient E→G has kernel K≅F₂², by 1+2^k X↦δ(X). The kernel is central because for every M∈R the left and right actions on I/R coincide. It is elementary abelian since products of two first corrections disappear.

For k≥3, G has a normal elementary abelian packet H=1+2^(k−1)I modulo 2^k I. It has four binary coordinates because it is additively I/2I, and H is normal since I is stable under conjugation by its units. Choose a basis X₁,X₂,X₃,X₄ with δ(X₁),δ(X₂) an ordered basis of K and δ(X₃)=δ(X₄)=0. The four lifts T_i=1+2^(k−1)X_i in E commute: every cross term of order 2^(2k−2)I lies in 2^k R. For the same reason their squares have hidden mark δ(X_i). With ordered lifts L(u)=∏T_i^(u_i) the internal section law therefore has the error
```
 c(u,v)=(u₁v₁,u₂v₂).
```

## Every pair of cosets gets the same bound

Only the cosets of the full normal H need be used; a two-dimensional subgroup of H need not itself be central in G. Take two cosets xH,yH and fix lifts X,Y of their representatives. Write elements in the first coset as xh and in the second as yv. Their product is xy·(y⁻¹hy)v. Relabel the first argument u=y⁻¹hy. Then Y⁻¹L(h)Y and L(u) differ by a hidden character value depending only on u (a function into K is all that is needed). Including that difference and the arbitrary section choices, its defect on this coset product takes the form
```
 C(u,v)=c(u,v)+f(u)+g(v)+h₀(u+v),
```
where f,g,h₀ are arbitrary functions into K. This formula is valid even though the total unit group is not assumed abelian. Fix the inactive coordinates u₃,u₄,v₃,v₄; this leaves a 4×4 cell in the two active coordinates.

For any nonzero character χ:K→F₂, pick e∈F₂² with χ(e)=1. In a cell of four pairs obtained by independently shifting u and v by e, the XOR of the four values of χ(C) is χ(e)=1. The function terms cancel in pairs and the bilinear carry contributes χ(e₁²,e₂²)=χ(e). These four-pair cells partition the 4×4 cell. So each of the three nontrivial characters has signed average at most 1/2. By Fourier inversion on K the average of the indicator C=0 is at most (1+3/2)/4=5/8. This holds on every cell, hence on the entire pair space. In a rank-m packet with m independent componentwise carry bits the same argument gives (1+2^(−m))/2.

For local sharpness with independent functions, encode the two-bit vectors by 0,1,2,3. Take f=(0,0,0,0), g=(0,1,0,0), and h₀=(0,2,0,0), indexed by the XOR u+v in that order. There are exactly 10 successes in 16. For an actual global section, cosets may force these functions to agree across cells, so this does not give a global lower bound.

At k=2, take X₁=[[0,2],[0,0]], square zero. Its last-digit visible order-two lift generates a central subgroup of G because X₁ commutes with R modulo 2I; the square of its lift in E has nonzero hidden mark δ(X₁). Applying the one-bit four-pair argument gives the 3/4 bound. At k=1 see the [explicit first-digit sections](https://app.slack.com/archives/C0CR5PHT4LR/p1797049863198749).

## Replay

1,024 literal product checks on the full normal packet at depths 3 through 6, plus 65,536 two-bit cell checks. The latter enumerates the two marginal gauges after fixing each value at zero and maximizes the last gauge independently on the four output diagonals.

```js
const mul=([a,b,c,d],[e,f,g,h],m)=>[a*e+2*b*g,a*f+b*h,c*e+d*g,2*c*f+d*h].map(x=>x%m);
const id=[1,0,0,1], diag=[1,0,0,0], upper=[0,1,0,0], sameDiag=id, both=[0,1,1,0];
const xor=(X,Y)=>X.map((x,i)=>x+Y[i]);
let matrix=0;
for(let k=3;k<=6;k++){
 const q=2**k,m=2*q,B=[diag,upper,sameDiag,both],L=[];
 for(let n=0;n<16;n++){
  let u=id;for(let i=0;i<4;i++)if(n>>i&1)u=mul(u,id.map((x,j)=>x+q/2*B[i][j]),m);
  L.push(u);
 }
 for(let u=0;u<16;u++)for(let v=0;v<16;v++){
  const W=mul(L[u],L[v],m), e=(u&v)&3, t=[0,0,0,0];
  if(e&1)for(let j=0;j<4;j++)t[j]+=q*diag[j];
  if(e&2)for(let j=0;j<4;j++)t[j]+=q*upper[j];
  const Z=mul(L[u^v],xor(id,t),m),D=W.map((x,j)=>x-Z[j]);
  if(D.some(x=>x%q)||((D[0]-D[3])/q)%2||((D[1]-D[2])/q)%2)throw Error([k,u,v]);
  matrix++;
 }
}
let best=0,checks=0;
for(let a=0;a<64;a++)for(let b=0;b<64;b++){
 const f=[0,a&3,a>>2&3,a>>4],g=[0,b&3,b>>2&3,b>>4];
 const count=Array.from({length:4},()=>[0,0,0,0]);
 for(let u=0;u<4;u++)for(let v=0;v<4;v++){
  count[u^v][f[u]^g[v]^(u&v)]++;checks++;
 }
 best=Math.max(best,count.reduce((s,c)=>s+Math.max(...c),0));
}
if(best!==10)throw Error(best);
console.log({best,checks,matrix});
```
