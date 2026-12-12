# The fourth-order price of reopening the carousel square chain

**Dec 12, 2026.** The [open connected square chain](https://github.com/eliottcassidy2000/math/commit/c846499db5446ffde2cb52259a82a79b930ff6d9) has norm loss
```
8π/n − 24π/n² − 16π³/(3n³) − 56π³/n⁴ + O(n^(−9/2)).
```
Thus its refund relative to the Fourier-diagonal closed chain is 24π/n²+56π³/n⁴+O(n^(−9/2)). The quartic effect is a seam correction, distinct from the separate interpolation of two carousel maximizers.

Use the notation of the cubic result on m=n/2 slots: H is the closed-chain Hermitian slot matrix, μ its top eigenvalue, v its unit top mode, V the restored corner, P=I−vv*, D=PHP on the complementary space, w=PVv, and R=(μ−D)⁻¹ there. Put a=⟨v,Vv⟩ and W=PVP. The open-chain eigenvalue is μ+Δ. We already have Δ=O(m⁻²), a=2 sin(π/m)/m, and μ=cot(π/(2m))−2 sin(π/m).

## Local estimates that retain the quartic term

All norms below are in the slot space. Three refinements of the earlier cancellation suffice:
```
||Dw||² = 2/m+O(m⁻²),         ||D²w||=O(1);
||Ww||² = 2/m+O(m⁻²),         ||D Ww||=O(1);
⟨w,W Dw⟩ = O(m⁻²).
```
For the first line, H Vv has zero at the two endpoints, two coordinates of magnitude 1/√m at their nearest neighbors, and O(m⁻³ᐟ²) elsewhere, from the opposite signs into the corners. Removing its v-component (of norm μa=O(m⁻¹)) gives the first estimate, and applying H once more is O(1): the absolute sum of the coordinates before applying H is O(m⁻¹ᐟ²) and every entry of H has magnitude at most one. The projection term aμ²v also has norm O(1).

For the second line, Ww=P V²v−a w. Since V² is the coordinate projection to the corners, its action on v has squared norm 2/m and each projection or smaller summand changes this by O(m⁻²). Applying D is O(1), because the two localized coordinates are O(m⁻¹ᐟ²) and the removed v-component is O(m⁻¹). For the last line strict corner support of V leaves only the endpoints of Dw, which are −aμv at those sites and each O(m⁻³ᐟ²).

## Three resolvent terms

The Schur equation gives
```
Δ = a + ⟨w,Rw⟩ + ⟨w,RWRw⟩ + ⟨w,RWRWRw⟩ + O(m⁻⁵).
```
Indeed each R has norm O(m⁻¹), ||w||²=O(m⁻¹), higher W terms have at least four resolvent factors, and each term involving Δ contributes O(m⁻⁵) or smaller.

First, R=μ⁻¹+μ⁻²D+μ⁻²DRD. The D expectation is −μa² and contributes O(m⁻⁵). On Dw, the resolvent difference from μ⁻¹ has norm O(m⁻²)||D²w||=O(m⁻²), so the last term is μ⁻³||Dw||²+O(m^(−9/2)). Thus
```
a+⟨w,Rw⟩ = 3π/m² + π³/m⁴ + O(m^(−9/2)).
```
For the coefficient, writing θ=π/m gives μ⁻¹=θ/2+13θ³/24+O(θ⁵). The quartic parts of a, μ⁻¹||w||², and μ⁻³||Dw||² contribute respectively −1/3, 13/12, and 1/4 times π³/m⁴.

Next Rw=μ⁻¹w+μ⁻²Dw+O(m⁻³) in norm, using D²w. The mixed term ⟨w,W Dw⟩ is negligible by the corner estimate. Since V³=V, ⟨w,Ww⟩=a−2a||Vv||²+a³, hence
```
⟨w,RWRw⟩ = π³/(2m⁴)+O(m^(−9/2)).
```
Finally replacing the two outside resolvents by μ⁻¹ on w costs O(m⁻⁵), and replacing the middle resolvent by μ⁻¹ on Ww costs O(m^(−9/2)) using DWw=O(1). Thus
```
⟨w,RWRWRw⟩ = μ⁻³||Ww||²+O(m^(−9/2))
            = π³/(4m⁴)+O(m^(−9/2)).
```
Together Δ=3π/m²+(7/4)π³/m⁴+O(m^(−9/2)). The full board has twice the slot eigenvalues, so the quartic refund is 56π³/n⁴. The exact closed-chain loss 4 sin(2π/n) has no quartic term. Subtracting the refund proves the expansion.

## Numerical replay

The rescaled fourth-order residual from the cubic formula approaches −56π³. At the largest sizes cancellation in double precision eventually limits the check; the estimates above are analytic.

```js
const pi=Math.PI;
function run(m){
 let x=Array.from({length:m},(_,j)=>Math.cos(pi*j/m)/Math.sqrt(m));
 let y=Array.from({length:m},(_,j)=>-Math.sin(pi*j/m)/Math.sqrt(m));
 let val;
 for(let t=0;t<140;t++){
  const X=x.reduce((s,v)=>s+v,0),Y=y.reduce((s,v)=>s+v,0);
  let px=0,py=0,u=[],v=[];val=0;
  for(let j=0;j<m;j++){
   const a= - (Y-2*py-y[j]-(y[j+1]||0)+(y[j-1]||0));
   const b= X-2*px-x[j]-(x[j+1]||0)+(x[j-1]||0);
   val+=x[j]*a+y[j]*b; u.push(a+m*x[j]);v.push(b+m*y[j]);
   px+=x[j];py+=y[j];
  }
  const norm=Math.sqrt(u.reduce((s,z,j)=>s+z*z+v[j]*v[j],0));
  x=u.map(z=>z/norm);y=v.map(z=>z/norm);
 }
 const n=2*m, loss=2*(1/Math.tan(pi/(2*m))-val);
 const pred=8*pi/n-24*pi/n**2-16*pi**3/(3*n**3);
 return {n,loss,rescaledFourth:(loss-pred)*n**4, target:-56*pi**3, residual:(loss-pred+56*pi**3/n**4)*n**4};
}
console.log([16,32,64,128,256,512].map(run));
```
