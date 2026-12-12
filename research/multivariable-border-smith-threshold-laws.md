# Joint Smith thresholds for a multivariable affine alternating border

**Dec 12, 2026.** In an alternating chart with a frozen core and one marked border affine in d p-adic variables, **any simultaneous set of cumulative Smith lower bounds is either empty or one affine congruence coset** in parameter space. Its exact Haar mass is a Smith determinant calculation in just the d parameter columns. An infeasible marked packet has a witness using at most d+1 of its scalar congruences, sharply; this remains sharp even if all d+1 constraints are requested as distinct cumulative Smith levels of one border. For one variable, all joint threshold tests are just intersections of balls, and the entire truncated joint law can be recovered from their inclusion tree. This extends the [scalar border envelope](https://github.com/eliottcassidy2000/math/commit/35b1a9f58a897333be939a154e641cd8b1c5e257) without claiming that an arbitrary affine border arises from raw Rule 30.

## Turn the Pfaffian thresholds into congruences

Fix an integral paired basis of the core with finite block exponents a₁≤⋯≤a_r and let S_k be their partial sums. Each coordinate v_i(t) of the border is an integral affine form in t∈Z_p^d. In block i, the term using a border entry must replace that block among the available core pairs. Thus to impose F_k≥f_k for k≤r, first check f_k≤S_k (the core Pfaffians). Then require each border entry in block i to satisfy
```
v_i(t) = 0 mod p^[max(0,f_k−S_(k−1)−max(a_k−a_i,0))].
```
For each border entry on a core zero slot, the required depth is max(0,f_k−S_(k−1)). If there is an extra potential pair, the threshold on F_(r+1) likewise gives depth max(0,f_(r+1)−S_r) on every zero-slot entry. The remaining infinite exponents cause no finite conditions. Multiple bounds simply retain the deepest requested congruence for each border coordinate. The reason the scalar-envelope proof survives unchanged is that only one marked entry can appear in each contributing normal-form Pfaffian.

Write the resulting mixed-precision system as A_i t=b_i mod p^h_i and H=max h_i. Multiply row i on both sides by p^(H−h_i). In the resulting single-modulus matrix C mod p^H, take integral Smith exponents α_i for the nonzero pivots. If the transformed right side fails the necessary row divisibility (or a zero row), the event is empty. Otherwise its probability is
```
p^[− Σ_i max(H−α_i,0)].
```
Indeed each active Smith coordinate must take one specified residue modulo p^(H−α_i). This also gives every exact joint mass by finite differencing the joint upper tails, after capping valuations at any desired finite precision.

## Sharp compatibility budget

At the common modulus, select at most d original scaled coefficient rows forming a basis of their integral Z_p row lattice. Existence of such a subset follows by taking a basis among their images in the true row lattice modulo p. If the basis equations fail they already give a witness. Otherwise each other row's value is forced modulo p^H by its integral basis coefficients; an inconsistent value gives a witness consisting of that row and the basis rows. Consequently at most d+1 scalar congruences suffice. This is the same mechanism as the [marked affine Helly bound](https://github.com/eliottcassidy2000/math/commit/f68bfec45f58e93ac6b73fe42c0e3f06e807953e), with a direct realization as Smith reads.

To realize it at distinct Smith levels, replace t−c_i by any chosen integral affine form L_i(t) in the scalar capped construction. More explicitly, choose caps h_i>0, start b₁=0, set a_i=b_i+∑_(j≤i)h_j and b_(i+1)=a_i, and use block border coordinates (p^b_i L_i(t),p^(b_i+h_i)). Exactly the dominance calculation of the scalar construction gives
```
F_i = S_(i−1)+b_i+min(v_p(L_i(t)),h_i).
```
Therefore these distinct Smith levels can encode arbitrary affine congruences at arbitrary specified depths. With d+1 levels take t_i≡0 for each i modulo p^H and ∑t_i≡p^(H−1) modulo p^H. Every proper subset works, the full set fails, and the failure first appears at depth H. This gives sharpness without needing an assumption about arbitrary sign-valued tournament realizations.

## One-variable compression

For d=1 a nontrivial linear congruence is one p-adic ball; several for a given Smith threshold still intersect in a ball or are inconsistent. Consequently the probability of any compatible collection of cumulative thresholds equals the smallest individual probability, and compatibility of a collection is equivalent to pairwise compatibility. For a finite precision menu, form the laminar tree of its distinct nonempty proper threshold balls. Each ball minus its immediate children, together with the complement of the maximal balls, is an atom on which all reads are fixed. Their masses are obtained by subtracting the children's Haar masses. With B distinct proper threshold balls there are at most B+1 read vectors, without enumerating all p^H parameters. The bound is attainable in arbitrary capped-border charts, for instance by one primitive affine form capped at B (there are B+1 valuation values). This points out why a one-parameter chart can have many centers but still has a compact exact joint distribution.

## Exact replay

Compare modular Smith elimination with literal enumeration for 432 mixed-depth affine systems:
```js
const mod=(x,Q)=>(x%Q+Q)%Q;
function count(p,H,C,b,d){
 const Q=p**H,A=C.map((a,i)=>[...a.map(x=>mod(x,Q)),mod(b[i],Q)]);
 let product=1,k=0;
 for(;k<d&&k<A.length;k++){
  let u=k,v=k,h=Q;
  for(let i=k;i<A.length;i++)for(let j=k;j<d;j++)if(A[i][j]){
   let f=1;while(A[i][j]%(f*p)===0)f*=p;
   if(f<h){u=i;v=j;h=f;}
  }
  if(h===Q)break;
  [A[k],A[u]]=[A[u],A[k]];
  for(const r of A)[r[k],r[v]]=[r[v],r[k]];
  let w=1;while(mod(A[k][k]*w,Q)!==h)w++;
  A[k]=A[k].map(x=>mod(w*x,Q));
  if(A[k][d]%h)return 0;
  for(let i=k+1;i<A.length;i++){
   const c=A[i][k]/h;A[i]=A[i].map((x,j)=>mod(x-c*A[k][j],Q));
  }
  for(let j=k+1;j<d;j++){
   const c=A[k][j]/h;for(let i=0;i<A.length;i++)A[i][j]=mod(A[i][j]-c*A[i][k],Q);
  }
  product*=h;
 }
 return A.slice(k).some(r=>r[d])?0:product*Q**(d-k);
}
let seed=724441;function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%n;}
let checks=0;
for(const p of [2,3])for(let H=1;H<=3;H++)for(let d=1;d<=3;d++)for(let j=0;j<24;j++){
 const Q=p**H,r=1+next(6),depth=Array.from({length:r},()=>next(H+1)),A=depth.map(()=>Array.from({length:d},()=>next(Q))),b=depth.map(()=>next(Q));
 let literal=0;
 for(let z=0;z<Q**d;z++){
  const x=Array.from({length:d},(_,i)=>Math.floor(z/Q**i)%Q);
  if(A.every((a,i)=>(a.reduce((s,w,k)=>s+w*x[k],0)-b[i])%(p**depth[i])===0))literal++;
 }
 const C=A.map((a,i)=>a.map(x=>x*p**(H-depth[i]))),v=b.map((x,i)=>x*p**(H-depth[i]));
 if(count(p,H,C,v,d)!==literal)throw Error([p,H,d,j]);checks++;
}
console.log({checks});
```
