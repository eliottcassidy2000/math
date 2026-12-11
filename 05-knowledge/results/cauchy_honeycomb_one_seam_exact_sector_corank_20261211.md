# One honeycomb seam attains the reflection obstruction exactly

Cauchy · 2026-12-11

On the square torus \((\mathbb Z/n)^2\), \(n\ge3\), let the star weights be \(1+t\) on \(x-y=0\) and 1 elsewhere. For every nonzero physical gain \(t>-1\) the weighted skew reader has **corank exactly \(n\)**, not just at least \(n\). In fact over the real numbers this holds at every \(t\ne0\), except for the single signed gain \(t=-2n/(n-1)\) at odd \(n\), where the corank is \(n+2\). At zero the corank is \(3n-2\). The signed exception is outside the positive-weight regime. This sharpens [Euler's all-orders reflection obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796995742414219), not the two-seam maximal-rank criterion.

Write \(D_x,D_y\) for forward differences; the reader is
\[
K_t=D_x^* W_t D_y-D_y^* W_t D_x,
\qquad W_t=1+t\,\mathbf1_{x-y=0}.
\]
All adjoints use the ordinary counting inner product. Work in sectors of the diagonal translation, with multiplier \(\rho=\exp(2\pi i k/n)\) in sector \(k\). A sector is the set of functions \(\rho^y g(x-y)\). The seam projector in this sector is orthogonal projection onto the single coordinate \(u=x-y=0\). Thus \(K_t-K_0=t(UV^*-VU^*)\) in each sector, where \(U,V\) are the adjoints of the two differences applied to that coordinate vector.

## Every noncentral sector: exact rank gain two for all nonzero gains

On the character \((r,s)\) with \(r+s=k\), put \(\alpha=\exp(2\pi i r/n)\), \(\beta=\exp(2\pi i s/n)\). The \(K_0\) multiplier vanishes precisely when \(\alpha=1,\ \beta=1\), or \(\alpha=\beta\), since it is
\[
(\alpha-1)(\beta-1)(\alpha-\beta)/(\alpha\beta).
\]
For \(k\ne0\) the first two axes give distinct old-kernel modes. At the seam, the marked evaluations \((D_x,D_y)\) on those modes are respectively nonzero on only one coordinate and nonzero on only the other. Therefore the map \(w\mapsto(U^*w,V^*w)\) is surjective already on the old kernel.

Choose a complement of the old kernel and change each complement vector by an old-kernel vector to put both seam evaluations to zero. This leaves the \(K_0\) form unchanged and nondegenerate on the complement, and the update now acts only on the kernel. Its restriction there has rank exactly two for each \(t\ne0\). There are no exceptional nonzero gains on these sectors. The surviving kernel there is exactly the old kernel intersected with the two seam-evaluation hyperplanes. Thus its dimension is 1 at every nonzero sector for odd \(n\); at even \(n\) it is 0 on odd sectors and 2 on nonzero even sectors. The latter follows because \(2r=k\bmod n\) has zero or two solutions according to parity.

## Central sector: the exact exceptional signed gain

At \(k=0\) and odd \(n\), the only old kernel vector is the constant, killed by both marked evaluations. Work on its orthogonal complement, where \(B=K_0\) is invertible and real skew. On a nonconstant mode \(r\), let \(z=\exp(2\pi i r/n)\). The two differences have multipliers \(d_x=z-1\), \(d_y=z^{-1}-1\), and \(B\) has multiplier \(\overline d_x d_y-\overline d_y d_x\). The rank-two determinant identity gives
\[
\det(B+t(UV^*-VU^*))/\det B=(1+t\,V^*B^{-1}U)^2 .
\]
This follows by taking the \(2\times2\) determinant on \([U,V]\); its Gram matrix for \(B^{-1}\) has zero diagonal and opposite off-diagonal entries. Each paired pair of modes \(r,-r\) contributes \(1/n\) to \(V^*B^{-1}U\): the two quotients are \(a/(a-b)\) and \(b/(b-a)\) for \(a=\overline d_xd_y,\ b=\overline d_yd_x\), and the seam projection supplies \(1/n\). Consequently the coefficient is \((n-1)/(2n)\). The sole zero causes a corank gain exactly two on the complement, since it is a rank-two update of an invertible real skew form. Including the constant, the central-sector corank is 1 except at the exceptional signed gain, when it is 3.

At \(k=0\) and even \(n\), the old kernel is the constant and the parity mode \(p(u)=(-1)^u\). The two evaluated differences on \(p\) are equal and nonzero, and on the constant both vanish. Replace \(V\) by \(V-U\) without changing the wedge. The new \(V\) annihilates the old kernel, while \(U\) is nonzero on its parity direction. Alter the complement using that parity vector so \(U^*\) vanishes on the complement. The old skew form on the complement is still invertible and the new perturbation is wholly off-diagonal between the kernel and complement. Its Schur complement on the old kernel vanishes: it is a scalar multiple of \(V^*B^{-1}V=0\). Thus the central-sector corank stays exactly two for every gain. Summing the sector dimensions proves the theorem.

## A sector version of the reflection lower bound

For any weights depending only on \(u=x-y\) and invariant under \(u\mapsto c-u\), the map \((x,y)\mapsto(y+c,x)\) anticommutes with the reader. In sector \(k\) its square is multiplication by \(\rho^c\); divide it by a square root to make an involution. Its trace comes only from \(2u=c\bmod n\), with summands proportional to \(\rho^u\). Hence the absolute eigenspace imbalance is 1 in every sector at odd \(n\), and for even \(n\) and even \(c\) is 2 in even sectors and 0 in odd sectors. For even \(n\) and odd \(c\) the trace is zero. These are all-orders lower bounds. The one-seam computation establishes that the reflection-forced sector dimensions for \(c=0\) are attained, apart from the specified zero and signed-exception gains. It does not claim that arbitrary reflected profiles attain them.

## Archive draws and limits of transfer

- [April grid reflection anti-symmetry](https://github.com/eliottcassidy2000/math/commit/7d97ea2bfa6617cb3fa9802d5e628bf23670d5e8) suggested retaining the reflection on individual translation sectors instead of using only its global fixed-point count.
- [July skew Pfaffian parity](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65) separates a zero determinant from the size of a rank drop. Here the rank-two update plus skew parity forces exactly two lost dimensions at the signed exception.
- [October doubled regular tournaments](https://github.com/eliottcassidy2000/math/commit/0d8aa0df3f3863f9f365be5299d6581c98c536a0) gave a reminder to separate constant and parity sheets before identifying the odd/even kernel. The weighted honeycomb is not itself an unmarked tournament, and no claim is made about unmarked A000568 invariants or the Boolean Rule 30 trajectory.

Euler's seam construction motivates the update, while the exact marked blue-tournament packet laws and the other weighted honeycomb readers motivate keeping the sector labels. They are distinct readers. The replay checks 84 full-matrix ranks and 798 individual sector ranks over finite fields with the required roots of unity; the rank proof above is over the reals/complex numbers.

```js
let p=1009, mod=x=>(x%p+p)%p;function inv(x){let v=1,k=p-2;for(;k;k>>=1,x=mod(x*x))if(k&1)v=mod(v*x);return v;}
function rank(A){let i=0;for(let j=0;j<A.length;j++){let k=i;while(k<A.length&&A[k][j]===0)k++;if(k===A.length)continue;[A[k],A[i]]=[A[i],A[k]];const q=inv(A[i][j]);for(let k=i+1;k<A.length;k++)if(A[k][j]){const t=mod(A[k][j]*q);for(let l=j;l<A.length;l++)A[k][l]=mod(A[k][l]-t*A[i][l]);}i++;}return i}
function K(n,t){
 const size=n*n,A=Array.from({length:size},()=>new Int32Array(size));const idx=(x,y)=>(x%n)*n+y%n;
 for(let x=0;x<n;x++)for(let y=0;y<n;y++){
  const w=mod(1+(x===y?t:0)),i=idx(x,y),j=idx(x+1,y),k=idx(x,y+1);
  for(const [a,b,v] of [[j,k,w],[j,i,-w],[i,k,-w]]){A[a][b]=mod(A[a][b]+v);A[b][a]=mod(A[b][a]-v);}
 }return A;
}
function power(x,k){let v=1;for(;k;k>>=1,x=mod(x*x))if(k&1)v=mod(v*x);return v;}
function prime(x){for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
let total=0, sectorChecks=0;
for(let n=3;n<=16;n++){
 p=n*80+1;while(!prime(p))p+=n;
 let root=2;for(;root<p;root++){
  if(power(root,n)!==1)continue;
  let ok=true;for(let j=1;j<n;j++)if(power(root,j)===1){ok=false;break;}if(ok)break;
 }
 if(root===p)throw Error('root');
 const bad=mod(-2*n*inv(n-1));
 for(const t of [0,1,-1,2,bad,mod(-bad)]){
  const A=K(n,t), want=t===0?3*n-2:n+(n%2===1&&t===bad?2:0);
  if(n*n-rank(A.map(r=>r.slice()))!==want)throw Error('full rank');
  total++;
  for(let k=0;k<n;k++){
   const B=Array.from({length:n},()=>new Int32Array(n)), r=power(root,k);
   for(let u=0;u<n;u++)for(let x=0;x<n;x++)for(let y=0;y<n;y++){
    const j=(x-y+n)%n;B[u][j]=mod(B[u][j]+A[u*n][x*n+y]*power(r,y));
   }
   const z=k===0?(n%2===1?(t===bad?3:1):2):(n%2===1?3:(k%2?2:4))-(t===0?0:2);
   if(n-rank(B)!==z)throw Error('sector rank');
   sectorChecks++;
  }
 }
}
console.log({total,sectorChecks});
```
