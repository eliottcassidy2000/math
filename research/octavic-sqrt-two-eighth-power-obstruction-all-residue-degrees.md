# The sqrt(2) octavic chart needs ramification eight for rational-ratio eighth powers

This extends the [principal-unit gate](https://github.com/eliottcassidy2000/math/blob/22bc1c77360f96fa14bda40038e729f7c5efd011/research/octavic-balanced-dyadic-principal-unit-gate.md) and the [residue-degree-one eighth-power veto](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d652d60bac94cc3cee6812162d384555d2c6100a/sources/octavic-sqrt-two-eight-power-residue-degree-one.md), which left larger residue fields open. It pertains to the explicit W=√2, X=Y chart, not every balanced W. The [released common-exponent theorem](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-12/src/P/M02276.lean#L294-L305) supplies the projective comparison context, not the rational-ratio hypothesis used here.

**Claim.** In every finite unramified extension L of K=Q₂(W,X), no rational 2-adic unit r satisfies X⁴/r∈L^×⁸. In particular no enlargement of residue degree at ramification four repairs this example. For exponent eight the chart with rational ratios is realizable at ramification **exactly eight**.

## Local calculation

Let t=X+1. From X+X⁻¹=W−2 and W²=2,
```
t⁴−2t²+4t−2=0,       W=t²/X.
```
The polynomial is Eisenstein, so K=Q₂(t) has ramification four and t is a uniformizer. The same polynomial remains Eisenstein over the maximal unramified subfield of any L containing K with ramification four. Thus the integral basis 1,t,t²,t³ (disjoint integer valuation classes modulo four) is valid over those unramified coefficients, and 8 is precisely the ideal of valuation at least twelve.

If X⁴/r is an eighth power of a unit u, reduction gives residue(u)⁸=1 because X and r have residue 1. Hence u is principal (raising to eight is injective in a finite field of characteristic two). Three squarings take 1+𝔪² into 1+𝔪¹²: the valuation lower bounds are 4,8,12. Therefore u⁸ mod 8 depends only on the coefficient a=(u−1)/t mod t. Choose any lift A of a and use u₀=1+A t. The quartic relation and the fourth-power binomial expansion give
```
((u₀⁴−1)/2) mod t = a⁴,
((u₀⁸−1)/4) mod t = a⁸+a⁴.
```
In particular u⁸ ≡1 mod valuation eight, regardless of a. In the same integral basis,
```
X⁴ ≡ 3+4t³ mod 8.
```
Rational r≡1 or 5 mod 8 would give valuation four for X⁴/r−1, impossible. Only two cases remain:

- **r≡3 mod 8.** The target is 1+4t³ mod 8, so a⁸+a⁴=0 forces a=0 or 1. The lifts 0 and 1 both give (1+A t)⁸≡1 mod 8, not the target.
- **r≡7 mod 8.** The target is 5+4t³ mod 8, so a⁸+a⁴=1. This forces a to be one of the two primitive cubic roots in the residue field (or there is no root). Use the corresponding lift A with A²+A+1=0 in the unramified coefficient ring. For either root the exact result is (1+A t)⁸≡5+4t² mod 8. It has the requested leading digit but the wrong next digit: 4(t²−t³) has valuation ten, less than twelve.

This exhausts arbitrary residue degrees. It also excludes the mixed-exponent relation for either marked reciprocal pair when both its exponents are divisible by eight and its ratio is rational: a quotient of powers with exponents divisible by eight would be an eighth power.

## Sharpness for exponent eight

Adjoin u=√X. The degree is two over K: otherwise X⁴ would be an eighth power in K, which the first casework excludes. This extension cannot have relative ramification one, by the same obstruction with r=1, so the ramification doubles to eight. In this field the projective vector for W=√2 is
```
[X² : X⁻² : −X² : −X⁻²] = [u⁸ : 1 : −u⁸ : −1].
```
Thus rational unit coefficients indeed suffice at ramification eight in this specific local chart. This is a sharp chart statement for the eighth-power test, not a generic mixed-exponent existence theorem.

## Small exact replay

The residue arithmetic below is the quotient modulo 8 by A²+A+1 and t⁴−2t²+4t−2. The A=0,1 checks use the rational subring; the coefficient ring also contains the unramified lifts of both primitive cubic roots.
```js
const md=x=>((x%8)+8)%8;
function mul(a,b){
 const c=Array.from({length:7},()=>[0,0,0]);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)
  for(let k=0;k<2;k++)for(let l=0;l<2;l++)c[i+j][k+l]+=a[i][k]*b[j][l];
 for(let j=6;j>=4;j--)for(let k=0;k<3;k++){
  c[j-2][k]+=2*c[j][k];c[j-3][k]-=4*c[j][k];c[j-4][k]+=2*c[j][k];
 }
 return c.slice(0,4).map(([a,b,d])=>[md(a-d),md(b-d)]);
}
const one=[[1,0],[0,0],[0,0],[0,0]];
function pow(z,n){let a=one;for(;n;n>>=1,z=mul(z,z))if(n&1)a=mul(a,z);return a;}
const xx=pow([[7,0],[1,0],[0,0],[0,0]],4);
if(xx.join()!=="3,0,0,0,0,0,4,0")throw Error(xx);
for(const A of [[0,0],[1,0],[0,1],[7,7]]){
 const p=pow([[1,0],A,[0,0],[0,0]],8);
 const want=A[1]?"5,0,0,0,4,0,0,0":"1,0,0,0,0,0,0,0";
 if(p.join()!==want)throw Error(p);
}
```
