# The finite carousel determinant rounds the continuum pole on the n⁻² scale

2026-12-12. **Proved for the extremal finite spectral profile.** [The all-even-order comparator](hadamard_even_carousel_all_orders_odd_cut_rearrangement_20261212.md) and the [finite quotient formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797053370327629) identify the exact maximizer. Here we extract its first finite corrections and its crossover at t=π/2. This is about the spectral determinant ratio, not finite Hamilton-path counts or probabilistic bias beyond the range of that model.

## Effective order and the exact profile

For A/n, the effective transitive order is m=n at odd n, and m=n/2 at even n. At even n the extremal paired field is a sign conjugate of T_m⊗J₂, whose nonzero spectrum after division by n is that of T_m/m. At odd n, use the [ordinary all-moment upper bound](hadamard_carousel_hamilton_determinant_exact_20261212.md) and the balanced odd switching of T_n. The resulting maximum of the determinant profile on its common pole-free interval is
```
 R_m(t) = [(1+t/m)^m+(1−t/m)^m]/[2 Re(1+it/m)^m].
```
Indeed each odd absolute-moment gap is nonnegative, and their generating series converges until the first possible pole. For m≥2 that pole is (t_m=m\tan(\pi/(2m))), interpreted as m=2 giving t_m=2. For 0≤t<m the formula can also be written
```
 R_m(t) = exp(−m atanh(t²/m²))
          · cosh(m atanh(t/m)) / cos(m atan(t/m)).
```

## Interior: the parity effect starts one order before the angle correction

Uniformly for t in compact subsets of (−π/2,π/2), writing (R_\infty=\cosh(t)/\cos(t)), the log deficit is
```
 log R_∞(t) − log R_m(t)
   = t²/m + [t³/(3m²)] (tan t−tanh t) + O(m^−4).
```
The exact modulus prefactor contributes t²/m+O(m⁻⁵); the two angles are (t+t^3/(3m^2)+O(m^{-4})) and (t-t^3/(3m^2)+O(m^{-4})), respectively. Thus at the same nominal vertex count the leading penalty has coefficient t² on the odd subsequence and 2t² on the even one. Removing the explicit modulus prefactor exposes the second-order difference between the circular and hyperbolic angle transports. There is no term of order m⁻³.

## Critical: parity becomes a factor of four

Set (k=\pi/2,\ c=k^3/3=\pi^3/24). Then
```
 t_m = k+c/m²+O(m^−4).
```
Take (t=k+s/m^2) with s in a fixed compact subset of (−∞,c). The denominator angle is (k+(s-c)/m^2+O(m^{-4})); the numerator angle tends to k, with error O(m⁻²). It follows that uniformly in this window
```
 R_m(k+s/m²)/m²
   = [cosh(k)/(c−s)] [1−k²/m + O(m^−2)].
```
Three consequences make the order of limits explicit:
- At t=k the continuum profile has a pole, while the finite profile grows as (\cosh(k)m^2/c). In n² units the odd subsequence has four times the even subsequence's leading value.
- If t=k−s/m² with fixed s>0, the finite-to-continuum ratio tends to (s/(s+c)), not one.
- In vertex units t=k+s/n², both parity subsequences share the range s<c; more generally when (m/n=\vartheta\in\{1,1/2\}) the finite limit is (R_m/n²\to\cosh(k)/(c/\vartheta²-s)) for (s<c/\vartheta²). The even pole therefore sits four times as far from k on the n⁻² scale.

The limiting pole location and the numerator constant are part of the same finite formula; no passage from a dense graphon asymptotic to a finite Hamilton count is involved.

## Exact controls

114 BigInt determinant checks between the polynomial formula and the transitive matrices for orders 2–20, using the square of the imaginary-argument determinant as a real determinant. The final numerical line illustrates the edge convergence but is not used in the proof.

```js
const B=n=>BigInt(n);
function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*B(n-j+1)/B(j);return x;}
function det(M){
 M=M.map(r=>r.slice());let p=1n,s=1n;
 for(let k=0;k<M.length-1;k++){
  let j=k;while(j<M.length&&!M[j][k])j++;if(j===M.length)return 0n;
  if(j!==k){[M[j],M[k]]=[M[k],M[j]];s=-s;}
  const a=M[k][k];
  for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++)M[i][j]=(a*M[i][j]-M[i][k]*M[k][j])/p;
  for(let i=k+1;i<M.length;i++)M[i][k]=0n;p=a;
 }
 return s*M.at(-1).at(-1);
}
let checks=0;
for(let m=2;m<=20;m++)for(const [num,den] of [[1,3],[1,1],[4,3]]){
 const N=B(num),Q=B(m*den),A=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>B(Math.sign(j-i))));
 let r=0n,s=0n;
 for(let j=0;j<=m;j+=2){const z=choose(m,j)*Q**B(m-j)*N**B(j);r+=z;s+=B((-1)**(j/2))*z;}
 const X=A.map((row,i)=>row.map((v,j)=>i===j?Q:N*v));
 const Y=A.map((row,i)=>row.map((_,j)=>row.reduce((q,z,k)=>q+N*N*z*A[k][j],i===j?Q*Q:0n)));
 if(det(X)!==r||det(Y)!==s*s)throw Error([m,num,den]);checks+=2;
}
function R(m,t){return Math.exp(-m*Math.atanh((t/m)**2))*Math.cosh(m*Math.atanh(t/m))/Math.cos(m*Math.atan(t/m));}
const edge=Math.PI/2,c=edge**3/3;
console.log({checks,edge:[64,256,1024,4096].map(m=>[m,R(m,edge)/m**2]),target:Math.cosh(edge)/c});
```
