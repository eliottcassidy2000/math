# Three-dimensional short spans at odd primes, and a census for every dimension

The [uniform first-residual-digit theorem](kaczynski_polarized_critical_short_span_uniform_all_depths_20261211.md) makes rare short-span questions finite at fixed p, even when the lifting depth grows with horizontal rank R. In the critical horizontal chart, use strict scaled radius 1. For each odd prime p≥5, put m=(p²+1)/2. Then
```
P(real short span has dimension at least 3)
    ~ binom(m,2) · 2^(m−1) · binom(R,m) · p^(−R).
```
The span is exactly three-dimensional at leading order. This is the next rare threshold after the two-dimensional exceptional event. It is a statement in the conditioned Haar model, not about the prevalence of arithmetic Frobenius markings.

## How the third dimension costs a second switch

At denominator p, the nonzero short vectors are the integer representatives y of surviving residue lines with ||y||²<p², divided by p. Their support is exactly that of the residue vector, since a nonzero representative of residue zero would already have absolute value at least p. There are only polynomially many eligible lines for fixed p, and each survives with probability p^(−R). Two distinct lines survive together with probability p^(−2R+1): in a basis starting with their independent generators, symmetry forces two columns to vanish with one shared entry. The uniform higher-denominator error is o_p(p^(−R)) by the cited theorem. Thus it suffices to count individual lines.

Put h=(p−1)/2. If a line has two centered short reps whose multipliers are not opposite, the squared costs of the two reps sum to at least five at each supported coordinate (the two magnitudes cannot both be one). Their support has size at most 2(p²−1)/5, strictly below m. Otherwise, up to overall sign, start with the unique centered choice. An alternative lift flips a coordinate of absolute value u to one of magnitude p−u, increasing squared norm by p²−2pu. A coordinate can contribute a new span direction exactly when its flip is affordable individually: all costs are nonnegative, and combined flips are then already in the span of the corresponding coordinate vectors and the center.

Dimension at least three requires two affordable flips. If their magnitudes are u≤v≤h and the support size is M, the centered cost is at least M−2+u²+v². The cost including the flip at u must still be ≤p²−1, giving
`M≤2pu−u²−v²+1≤2ph−2h²+1=(p²+1)/2`.
The last maximization is strict before u=h. Equality forces both magnitudes h and every other magnitude one. Those two flips are individually affordable and all other ones are unaffordable since h≥2. The centered vector has a nonzero entry outside the switch slots, so the span is exactly three. The two slots and the signs are visible up to simultaneous negation, giving binom(m,2)·2^(m−1) possibilities per support. Smaller supports contribute O_p(R^(m−1)) lines. For p=3 the types h and 1 coincide, so the leading support is still five but the coefficient is 16 and the span is five-dimensional.

## Exact finite reduction for all fixed dimensions

The same idea yields a polynomial census of leading one-line contributions. Set n_j to the number of coordinates of absolute residue type j, j=1,…,h, in an active centered representative, and m=Σ n_j. Enumerate n with Σj² n_j≤p²−1. For each multiplier λ=1,…,h take the signed centered residues w_(λ,j) of λj; call λ active if Σ n_j w_(λ,j)²<p². A type is switchable if for at least one active λ its one-coordinate switch fits the budget. This marks all its n_j coordinates. The span dimension is the number of marked coordinates plus the rational matrix rank of the rows (w_(λ,j)) restricted to active λ and present unmarked types. The reason is that after quotienting out the coordinate directions, each residual row is constant within its type. Sign patterns on the original coordinates change only the frame.

If L is the number of active multipliers, this histogram contributes
`2^(m−1) · (m! / ∏n_j!) · binom(R,m) / L`
to the number of lines at its span dimension. Indeed exactly 2L representatives of the line were counted by requiring the initial centered vector to be active. Summing the appropriate terms and multiplying by p^(−R) gives the event probability up to o_p(p^(−R)), uniformly through all depths; the pair-overlap error is exponentially smaller. This handles multiple active multipliers at higher span dimensions without assuming one remains dominant.

## Replay

The code returns the highest support and its exact coefficient for every span dimension at p=3,5,7,11,13. Fractions are accumulated using a common integer denominator.

```js
console.log((function(){
function stat(p,n){
 const h=(p-1)/2,values=[],active=[],free=Array(h).fill(false);
 for(let l=1;l<=h;l++){
  const w=n.map((_,j)=>{const z=l*(j+1)%p;return z>h?z-p:z;});
  const wgt=w.reduce((s,z,j)=>s+n[j]*z*z,0);
  if(wgt>=p*p)continue;
  active.push(l);values.push(w);
  for(let j=0;j<h;j++)if(n[j]&&wgt+p*p-2*p*Math.abs(w[j])<p*p)free[j]=true;
 }
 const B=values.map(w=>w.filter((_,j)=>n[j]&&!free[j]).map(BigInt));
 let rank=0;
 for(let j=0;B.length&&j<B[0].length;j++){
  const k=B.findIndex((row,i)=>i>=rank&&row[j]!==0n);
  if(k<0)continue;
  [B[k],B[rank]]=[B[rank],B[k]];
  for(let i=rank+1;i<B.length;i++)if(B[i][j]){
   const a=B[rank][j],b=B[i][j];B[i]=B[i].map((x,k)=>a*x-b*B[rank][k]);
  }
  rank++;
 }
 return [active.length, rank+n.reduce((s,x,j)=>s+(free[j]?x:0),0)];
}
function census(p){
 const h=(p-1)/2,N=Array(h).fill(0),out=new Map();
 const fact=Array.from({length:p*p},(_,i)=>BigInt(i));fact[0]=1n;
 for(let i=1;i<fact.length;i++)fact[i]*=fact[i-1];
 const mult=(n,m)=>n.reduce((z,x)=>z/fact[x],fact[m]);
 const patterns=[];
 function next(j,left,m){
  if(j===h){
   if(!m)return;
   const [L,d]=stat(p,N),key=m+":"+d;
   const den=Array.from({length:h},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
   const v=(1n<<BigInt(m-1))*mult(N,m)*(den/BigInt(L));
   out.set(key,(out.get(key)??0n)+v);
   return;
  }
  for(let a=0;a*(j+1)**2<=left;a++){N[j]=a;next(j+1,left-a*(j+1)**2,m+a);}
 }
 next(0,p*p-1,0);
 let best={};let den=fact[h];
 for(const [k,c] of out){
  if(c%den)throw Error("nonintegral");
  const [m,d]=k.split(":").map(Number);
  if(!best[d]||best[d][0]<m)best[d]=[m,String(c/den)];
 }
 return best;
}
return [3,5,7,11,13].map(p=>[p,census(p)]);
})());
```
