# At a side prime, the first p golden visits give a sharp Smith law

[Euler's odd-cycle return clock](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/research/rule90-odd-cycle-pair-stack-clock-return-smith.md) handles primes not dividing the side, where integral Fourier diagonalization is legal. At a side prime the modes thicken rather than separate. Their first p returning visits still admit an exact Smith formula, and visit p+1 exposes a new denominator.

Let N=p^r n with p odd, p≠5, r≥1, p∤n, and let (A_M(z)=∏_{j=0}^{M-1}F(z^{2^j})) for (F(z)=3+z+z^{-1}). Work over an unramified coefficient ring extending Z_p and splitting the n-th roots. Take the two reduced reciprocal roots α,α^(-1) of z²+3z+1. If their order d does not divide n, the entire p-primary ledger is trivial. Otherwise, for each n-th root of unity ζ let v be the number of j<M for which ζ^(2^j) reduces to α or α^(-1). Put s equal to the valuation of the difference between a characteristic-zero golden root and its Teichmüller lift; it is also v_p(Fib(d)) by the tame one-stencil formula.

**First-band law.** A ζ block with v=0 contributes nothing. If 1≤v≤p, its positive p-primary Smith exponents are
```
r (v−1 times),     r+v s (once);
```
all its other slots are zero. If r≥2 and v=p+1, this list cannot continue: the block has **exactly one slot of exponent r−1**. No statement about its remaining deeper slots is made here.

## Keep the actual local polynomial

Factor the tame part of (z^N-1) integrally and write z=ζx on the corresponding block, with x^(p^r)=1. In this block x≡1 on the reduced local spectrum. A nonvisit factor is a unit. On a visit the golden quadratic has a simple root in the relevant reduced class, and the derivative of x^(2^j) is a unit. Therefore (F(ζ^{2^j}x^{2^j})) is a unit times (x-ρ_j), where ρ_j∈1+pR is the unique appropriate 2^j-th root after dividing off ζ^(2^j). Every ρ_j−1 has valuation s since the exponent 2^j is a unit and the tame divisor is the Teichmüller lift of the named reduced root. The same holds for the reciprocal root by inversion. Thus this ζ block is presented by multiplication by
```
f(y)=(1+y)^(p^r)−1  on  S=R[y]/∏_(j visiting)(y−(ρ_j−1)),
```
with y=x−1. This follows by taking the quotient by the two monic relations in either order. Over the unramified extension a Smith diagonal retains the original p-exponents and multiplicities.

## The exact first band and its boundary

Reduction in the monic relation of degree v expresses y^k (k≥v) with coefficient of y^l divisible by p^(k−l), for 0≤l<v: use that all roots are in pR and induct on k. Also v_p(binom(p^r,k))=r−v_p(k), since binom(p^r−1,k−1) is a unit. When v≤p, this makes f/p^r integral in S. Indeed the terms k<p are already integral, while k≥p have reduced coefficients at least k−l−v_p(k)≥0. The latter terms cannot contribute to the constant or linear degree mod p, since p is odd. Mod p the multiplier f/p^r is therefore y times a unit in the truncated ring F_q[y]/y^v. Multiplication there has rank v−1. The determinant of multiplication by f has valuation v(r+s), by evaluating f at the roots (counted with multiplicity) and using the odd-prime valuation v_p(ρ_j^(p^r)−1)=r+s. Hence v−1 exponents equal r, and the last is r+v s.

At v=p+1 the k=p term is a surviving basis monomial y^p with valuation r−1. All k>p reduce into p^rS: for 0≤l≤p their lower valuation relative to p^r is k−l−v_p(k)≥0. The lower k<p terms also belong to p^rS. So multiplication by f/p^(r−1) reduces to a nonzero scalar times multiplication by y^p, of rank one in dimension p+1. This proves the exact single new shallow slot when r≥2.

## Actual small example and replay

For N=91, p=13, n=7, the order d is seven, the signed doubling period is three, and s=1. At M=7, two tame components receive three visits, four receive two. The 13-primary exponents are 1 eight times, 3 four times, 4 twice, and zero in the other 77 slots. Direct finite reduction verifies the entire 91 by 91 block:

```js
function badSmith(N,m,p,K){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(3*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}
const z=badSmith(91,7,13,5);
if(JSON.stringify(z)!=='{"0":77,"1":8,"3":4,"4":2}')throw Error(JSON.stringify(z));
```

Three archive bridges: [marked cyclotomic Smith pruning](https://github.com/eliottcassidy2000/math/commit/7853082b20ada81d99093a6a7d0aef96d3513ca5), [ramified golden matrix rather than scalar splitting](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd), and [divisor-lattice simultaneous norms](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) all retain the full local ring instead of merely the rational eigenvalue. The result concerns the marked pair-overlap stencil; it makes no integer-wall or arithmetic-descent claim.
