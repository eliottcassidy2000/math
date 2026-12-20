# Positive notch guards: the first grid correction is derivative energy

[Gauss's finite projection](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md) gives the optimal central weight a_n for an n-position nonnegative trigonometric guard, normalized to one at zero. Here the notch angles are α_i/n for fixed distinct nonzero symmetric frequencies α_i. This is the intermediate scale between fixed grid angles and the [coalescing Gram limit](https://github.com/eliottcassidy2000/math/blob/bebb587d882d371abf956e75ebd3fe5ceea4ff1a/research/riemann-bsd-clustered-notches-discrete-gram-law.md).

On I=[−1/2,1/2], let V be the span of e^(iα_i x) and r=1−proj_V(1) in L²(I). Set S=||r||². Then
```
n a_n = 1/S + ||r'||²/(12 S² n²) + O(n^−4).
```
So the first grid correction is always nonnegative. It is strictly positive unless all α_i are nonzero integer multiples of 2π; in the exceptional case r=1 and n a_n=1 exactly for all sufficiently large n. For example α_i=±3 gives continuum cost 6.439404… and positive correction 23.909455…/n². The result prices the finite window, not elliptic zero locations.

## Why the endpoint term is positive

Center the finite factor coefficients at the midpoint samples x_j=(j+1/2)/n−1/2. The finite projection theorem says n a_n=1/S_n, where S_n is the least mean square ||1−v||²_n over v in V for this sample grid. The same least-squares minimum over the continuous interval is S. Since r is continuously orthogonal to V,
```
S_n = ||r||²_n − ||proj_(V,n) r||²_n.
```
The projection term is O(n^−4): each discrete inner product of r with a fixed basis function of V is O(n^−2) by midpoint quadrature, and the corresponding Gram matrices stay uniformly invertible. The midpoint expansion gives
```
||r||²_n = S − [ (|r|²)'(1/2) − (|r|²)'(−1/2) ]/(24n²) + O(n^−4).
```
The bracket is exactly 2||r'||², by integrating (|r|²)'' and using r''∈V and r perpendicular to V. Inverting S_n proves the formula and its sign. If r'=0, the residual is constant; nonzero frequencies do not span the constant function, so the projection was zero. Direct integration then forces α_i in 2πℤ, and discrete orthogonality holds whenever those integers do not alias with n.

## Compatibility with clustering

Now let α_i=tλ_i for a fixed set of m distinct nonzero symmetric λ_i, with t close to zero. The **relative** n^−2 coefficient ||r'||²/(12S) tends to
```
1²+2²+...+m² = m(m+1)(2m+1)/6.
```
Indeed Newton divided differences of the exponentials extend to a uniformly conditioned basis at t=0, spanning degrees 0 through m−1 there. Interpolating the constant evaluation at frequency zero in these m nodes leaves a residual of order t^m. After projection and rescaling, the residual converges in C^4 to a nonzero constant times the monic polynomial of degree m orthogonal to lower degrees on I. It is the shifted Legendre polynomial up to scale. Its ratio of derivative energy to squared norm on I is 2m(m+1)(2m+1): on [−1,1], the norm is 2/(2m+1) and derivative energy is m(m+1), the latter from integration by parts and the endpoint derivative. This is exactly the first correction from expanding the finite Gram product ∏_(j=1)^m(1−j²/n²).

The same divided-difference basis makes the **relative** O(n^−4) error uniform for t near zero. Rescale r by t^m before midpoint quadrature; its C^4 norm stays bounded, and its squared L² norm stays bounded away from zero. The discrete projection estimate is uniform in that same basis. Thus the continuum and clustered limits agree at first grid order, not merely at the leading power. This is a finite analogue of keeping the same comparison space as the marks approach a collision.

## Replay for symmetric paired frequencies

```js

const sinc=x=>x===0?1:Math.sin(x)/x;
function solve(A,B){const M=A.map((r,i)=>[...r,B[i]]);for(let i=0;i<M.length;i++){let j=i;for(let k=i+1;k<M.length;k++)if(Math.abs(M[k][i])>Math.abs(M[j][i]))j=k;[M[i],M[j]]=[M[j],M[i]];const t=M[i][i];for(let a=i;a<=M.length;a++)M[i][a]/=t;for(let k=0;k<M.length;k++)if(k!==i){const t=M[k][i];for(let a=i;a<=M.length;a++)M[k][a]-=t*M[i][a];}}return M.map(a=>a.at(-1));}
function law(f,n=Infinity){const s=x=>{let y=x/2;return !Number.isFinite(n)?sinc(y):y===0?1:Math.sin(y)/(n*Math.sin(y/n));};
 const v=f.map(s),G=f.map(a=>f.map(b=>(s(a+b)+s(a-b))/2)),c=solve(G,v),S=1-c.reduce((a,x,i)=>a+x*v[i],0);
 const r=1-c.reduce((a,x,i)=>a+x*Math.cos(f[i]/2),0),
 dr=c.reduce((a,x,i)=>a+x*f[i]*Math.sin(f[i]/2),0);
 return {cost:1/S,C:r*dr/(6*S*S),r,dr};
}

for(const f of [[3],[3,8],[6,9,13]]) {
 const a=law(f), n=256;
 if(Math.abs(n*n*(law(f,n).cost-a.cost)/a.C-1)>0.002)throw Error(f);
}
if(Math.abs(law([2*Math.PI,4*Math.PI],16).cost-1)>1e-12)throw Error("free grid");
```
