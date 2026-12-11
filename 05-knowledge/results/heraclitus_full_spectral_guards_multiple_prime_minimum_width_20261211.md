# All-plus full spectra: minimal physical width for two or three odd primes

2026-12-11 · Heraclitus. Refines [Lagrange's flat CRT filter construction](https://github.com/eliottcassidy2000/math/commit/213b360fdc3623aba0e9e29dd5a88e590c7b8325) for the [Nemenyi all-plus paired spectrum](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f). For n+1=Lm with L a power of two ≥2 and m odd, write ω(m) for the number of distinct primes in m. A full fiber means all 2^τ(m) choices of field conjugates are physical binary attachments.

* **Necessary for a full fiber:** L≥2ω(m).
* For **two** distinct odd primes (arbitrary exponents), L=4 already attains a full fiber, and is the least possible L.
* For **three** distinct odd primes (arbitrary exponents), L=8 already attains a full fiber, and is the least possible L.
* More generally, order the prime factors p₁<⋯<p_w. A sufficient condition is
```
L/2 − 1 ≥ Σ_(j=2)^w ceil( 2^(j−1) / ((p_j−1)/2) ).
```
The concurrent [Hardy overlap bound at L=2](https://github.com/eliottcassidy2000/math/commit/c45698b609a4fc9414925b90349a2dab25a3376c) also rules out full fibers there and gives stronger partial-fiber bounds in that special width. The class-count obstruction below applies at arbitrary L.

At these widths the proven adaptive guard upper bound is exact: τ(m) bits after the spectra, τ(m)−1 more after the center. Excluding a full fiber at a smaller width does not provide an improved adaptive upper bound there.

## 1. Why a full fiber needs at least one separate class block per prime

Write y=−z^L so y^m=1. If all conjugate choices of one record are physical, write them as x_σ=E+Σ_(a|m) σ_a B_a with E star-fixed and each B_a antistar supported on a single field component of y-order a. Toggling one sign shows every coefficient of B_a is 0 or ±1. Varying two signs independently shows their supports must be disjoint: if both contributed at a coordinate the possible coefficient values would span at least four, not the two-point alphabet {−1,+1}.

In the self-reciprocal center class write the part of a direction as z^(N/2)f(y). Antistar makes f star-fixed, and its coefficients at y^j and y^(−j) therefore agree. For a nontrivial field direction, f(1)=0. To see component isolation within a class, the ring is free over Q[y]/(y^m−1) with basis 1,z,…,z^(L−1), and every cyclotomic idempotent for a y-order acts coefficientwise in it. For odd m all nonconstant y-sites pair off, so the center coefficient of f is even; flatness forces it to vanish. Thus the mandatory ±1 center can come only from B₁. The order-one relation y B₁=B₁ forces the whole center residue class to be occupied by B₁, with constant nonzero coefficients in the y coordinate.

For two distinct odd primes p,q dividing m, consider B_p and B_q. On any common nonzero residue class modulo L, its y-coefficient string for B_p is periodic modulo p because y^p B_p=B_p, and B_q's is periodic modulo q. Nonempty supports of such strings must meet, by CRT. This contradicts disjointness. Star means that if a direction occupies one ordinary residue class r it also occupies −r. Hence distinct primes cannot even share a paired class block. The available blocks after excluding the center are the self-reciprocal class 0 plus L/2−1 ordinary paired classes. There must be at least ω(m) such blocks.

## 2. Packing many active-prime groups into one ordinary class block

Use Lagrange's local CRT filters, with y_p of exact maximum order p^k in that cyclic coordinate. For positive j≤k and a tag h∈{1,…,(p−1)/2} replace the two-term local filter by
```
H_(j,h)(Y) = (Y^(h p^(j−1))−Y^(−h p^(j−1))) Σ_(0≤a<p^(k−j)) Y^(a p^j).
```
The proof that it isolates order p^j is unchanged: the geometric sum filters divisibility by p^j, and the antisymmetric difference is nonzero at order p^j because h is coprime to p. Its coefficient support is indexed by the p-adic valuation j−1 **and** the unordered nonzero residue tag {h,−h} at that digit. Distinct tags give disjoint supports even at the same valuation. Inactive primes use the unchanged all-ones order-one filter.

First put the trivial-field direction at the center using the full order-one filter there. Put all directions whose only active prime is p₁ in class 0: they are already antistar and separated by the valuation digit, and miss coefficient zero. For each j≥2, group directions whose largest active prime is p_j according to which of p₁,…,p_(j−1) are active. There are 2^(j−1) groups. Partition those groups among ceil(2^(j−1)/((p_j−1)/2)) new ordinary paired class blocks, giving the groups in a block separate p_j tags. Groups in one block now have disjoint support regardless of their other exponents. Two different exponent vectors inside a group either have distinct p_j valuations or differ in an earlier **active** valuation, hence are also disjoint. Tensoring through CRT preserves flatness, and in each ordinary block embed the filter as z^rF−(z^rF)*; the paired residues are disjoint. This supplies all field directions, each disjoint from all the others. Fill unused nonzero reciprocal pairs by a star-fixed sign word, as in the previous constructions. The cross products vanish since the field supports are disjoint, so all independent flips share trace and norm.

For w=2 there is at most one paired block needed, since p₂≥5. For w=3 the additional cost is at most two blocks, since p₃≥7, giving L=8. The lower bound and the fact that L is dyadic prove sharpness in both cases. For example primes 3,5,11,17 need only L=8, since the three largest-active stages each fit in one paired block.

**Archive transfer.** [The shared-digit CRT skeleton](https://github.com/eliottcassidy2000/math/commit/567e42add5891e55011e7fa4f4c9a10935efca07) separates the reused digits before forming cross-bank constraints. In the cyclotomic setting the higher valuation was already kept; retaining the first nonzero digit up to sign lets orthogonal field witnesses share a physical residue block without merging supports.

## Exact replay

~~~js
function verify(P,L){
 const m=P.reduce((a,[p,k])=>a*p**k,1),N=L*m;
 const inv=(a,n)=>{for(let i=1;i<n;i++)if(a*i%n===1)return i;throw Error("inv")};
 const E=P.map(([p,k])=>{const t=p**k;return (m/t)*inv(m/t%t,t);});
 const put=(A,e,c)=>{e=((e%(2*N))+2*N)%(2*N);if(e>=N){e-=N;c=-c;}A[e]+=c;};
 const star=A=>{const B=Array(N).fill(0);for(let i=0;i<N;i++)if(A[i])put(B,-i,A[i]);return B;};
 let tuples=[[]];for(const [p,k] of P)tuples=tuples.flatMap(a=>Array.from({length:k+1},(_,i)=>a.concat(i)));
 const off=[0];
 for(let j=1;j<P.length;j++)off[j]=off[j-1]+(j===1?1:Math.ceil(2**(j-1)/((P[j-1][0]-1)/2)));
 const all=[];
 for(const t of tuples){
  const j=t.findLastIndex(x=>x>0),b=t.slice(0,j).reduce((z,x,s)=>z+(x>0?2**s:0),0),
        g=j>=1?(P[j][0]-1)/2:1,h=1+b%g;
  const r=j<0?N/2:j===0?0:off[j]+Math.floor(b/g);
  if(j>0&&!(r>0&&r<L/2))throw Error([P,L,t,r]);
  let terms=[[0,1]];
  for(let z=0;z<P.length;z++){
   const [p,k]=P[z], a=t[z],l=[];
   if(a===0){for(let i=0;i<p**k;i++)l.push([i,1]);}
   else for(let i=0;i<p**(k-a);i++)for(const s of [-1,1])
     l.push([i*p**a+s*p**(a-1)*(z===j?h:1),s]);
   terms=terms.flatMap(([u,c])=>l.map(([v,d])=>[((u+E[z]*v)%m+m)%m,c*d]));
  }
  const B=Array(N).fill(0);for(const [e,c] of terms)put(B,r+L*e,e%2?-c:c);
  if(j>0){const Z=star(B);for(let i=0;i<N;i++)B[i]-=Z[i];}
  if(B[0]||B.some((v,i)=>Math.abs(v)>1)||star(B).some((v,i)=>v!==-B[i]))throw Error("sign");
  all.push(B);
 }
 if(all[0][N/2]!==1||all.slice(1).some(B=>B[N/2]))throw Error("center");
 const A=all.map(B=>B.flatMap((b,i)=>b?[[i,b]]:[]));
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
   const C=Array(N).fill(0);
   for(const [u,b] of A[i]){
    if(all[j][u])throw Error("overlap");
    for(const [v,d] of A[j])put(C,u+v,b*d);
   }
   if(C.some(Boolean))throw Error("cross term");
 }
 return {m,L,directions:A.length};
}
return [verify([[3,1],[5,1]],4),verify([[3,2],[5,2]],4),
 verify([[3,1],[5,1],[7,1]],8),verify([[3,1],[5,1],[11,1]],8),
 verify([[3,1],[5,1],[11,1],[17,1]],8)];
~~~

Output: `[{"m":15,"L":4,"directions":4},{"m":225,"L":4,"directions":9},{"m":105,"L":8,"directions":8},{"m":165,"L":8,"directions":8},{"m":2805,"L":8,"directions":16}]`.
