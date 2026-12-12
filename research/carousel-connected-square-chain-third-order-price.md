# Closing the square chain makes its carousel price diagonal; reopening it refunds a seam term

**Dec 12, 2026.** In the even antipodal-zero carousel on n=2m vertices, use the switched projective chart with two vertices at each slot. Delete the square between every successive pair of slots, but not the seam between the first and last slot. The norm loss from the original carousel has expansion
```
8π/n − 24π/n² − 16π³/(3 n³) + O(n⁻⁴).
```
If the seam square is deleted as well, the spectrum is exactly Fourier-diagonal and the norm loss for sufficiently large n is exactly 4 sin(2π/n). In particular reopening that single seam refunds 24π/n²+O(n⁻⁴), with no cubic term. This refines the [connected bounded-span witness](https://github.com/eliottcassidy2000/math/commit/0be7c56f0f47189720c5773c707c60e8f6e4e311). It is a calculation for these two patterns, not a stability theorem for arbitrary missing graphs.

## Reduce to the two-dimensional boundary perturbation

The switched unperturbed board is T⊗J₂, with T the m-by-m transitive sign matrix (positive above diagonal). Each square deletion removes an entire cross-slot block. The resulting board acts by twice the slot operator on pair-constant vectors, and by zero on pair differences.

Let S be the antiperiodic shift with upper superdiagonal 1 and lower-left corner −1. Then T=∑_(j=1)^(m−1)S^j. In particular the deletion of the m cyclic square blocks, including the seam, is F=S−S⁻¹. The Hermitian i(T−F) has Fourier eigenvalues
```
g(θ)=cot(θ/2)−2 sin θ,       θ=(2k+1)π/m, 0≤k<m.
```
Indeed S acts by e^(−iθ), and the two terms follow from a geometric sum and its one-shift difference. For sufficiently large m its top eigenvalue μ=g(π/m) is simple with gap of order m: the unperturbed gap is of order m and the nearest-shift correction has bounded operator norm. The lowest eigenvalue is its negative because the slot matrix is real skew before multiplying by i. This proves the exact closed-chain norm loss after restoring the factor two.

For the open chain restore the corner by V=i(E_(1,m)−E_(m,1)). Write H=i(T−F) and v_j=m^(−1/2)e^(−iπ(j−1)/m). Let P=I−vv*, w=PVv, and let R denote (μ−PHP)⁻¹ on the complementary space. Elementary calculations give, for θ=π/m,
```
a=⟨v,Vv⟩=2 sin θ/m;
||Vv||²=2/m;
⟨Vv,H Vv⟩=0;
||H Vv||=O(m⁻¹ᐟ²).
```
The quadratic expectation vanishes because H has zero entries in the corner block. For the last estimate Vv has two endpoint coordinates, both −i/√m up to O(m⁻³ᐟ²). At a slot other than the endpoints or their nearest neighbors, the signs to the two corners are opposite, so the leading endpoint contributions cancel. The O(1) exceptional slots each contribute O(m⁻¹ᐟ²). It follows that ||PHP w||=O(m⁻¹ᐟ²) and ⟨w,PHPw⟩=−μa².

## Keep enough precision to see the missing cubic term

Let λ be the top eigenvalue of H+V and Δ=λ−μ. The exact Schur equation is
```
Δ=a+⟨w,(λ−PHP−PVP)⁻¹ w⟩.
```
Weyl's bound and the order-m gap first bound this inverse by O(m⁻¹), giving Δ=O(m⁻²). Expand the inverse at R. The quadratic-and-higher resolvent remainder has norm O(m⁻³), so contributes O(m⁻⁴) when tested on w. The first-order Δ term also fits in that remainder. Since ||(R−μ⁻¹)w||=O(m⁻⁵ᐟ²), the first V correction is μ⁻²⟨w,Vw⟩+O(m⁻⁴). But V³=V, and projecting off v changes ⟨Vv,V(Vv)⟩ by at most O(a/m); hence ⟨w,Vw⟩=O(m⁻²).

For the base quadratic term use the exact expansion
```
R=μ⁻¹I+μ⁻²PHP+μ⁻²(PHP)R(PHP).
```
Its second term has contribution −a²/μ, and the last is O(m⁻⁴) by the bound on PHPw. Accordingly
```
Δ=a+||w||²/μ+O(m⁻⁴) = 3π/m²+O(m⁻⁴).
```
Here a=2π/m²+O(m⁻⁴), ||w||²=2/m−a², and μ⁻¹=π/(2m)+O(m⁻³). The physical-board refund is 2Δ=24π/n²+O(n⁻⁴). Expanding the exact 4 sin(2π/n) closed-chain loss gives the displayed open-chain result.

## Numerical replay

The slot matrix-vector product below uses one prefix sum per row, and shifted power iteration evaluates the displayed expansion. The proof supplies the error term; the floating-point values are a separate check.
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
 return {n,loss,rescaledFourth:(loss-pred)*n**4};
}
console.log([16,32,64,128,256,512].map(run));
```
