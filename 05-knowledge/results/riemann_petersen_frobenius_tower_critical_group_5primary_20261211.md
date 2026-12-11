# Three 5-adic critical directions in the level-11 Petersen cover tower

2026-12-11. The [level-11 pentagon lift](riemann_level11_crystalline_golden_defect_etale_all_depth_pentagon_20261211.md) supplies a single moving phase cycle of length m=5^k, with a named port rule. Let X_k=GP(5^k,2) have an outer ±1 rail, inner ±2 rail, and equal-index spokes. These are graphs defined by the lifted ports, not by all disjoint pairs at higher levels.

**Exact result.** The 5-primary critical group of X_k is (Z/5^k Z)^3. Under projection from depth k+1 to k the pushforward is ordinary reduction on a single rank-three 5-adic module; the pullback is multiplication by five times a unit. The same critical module occurs on the compatible dodecahedral double-cover tower. Thus the étale cycle length controls the exponent of the graph critical group, but not a rank-two Tate or crystalline carrier.

## 1. Geometry and what survives the Moore transition

At k=1 the degree-two Moore pentagon becomes the degree-three Moore Petersen graph. The cubic Petersen graph is also the [antipodal quotient of the dodecahedron](bridge_19_20_21_20261201/README.md); its two-rail lift GP(10,2) is dodecahedral. In the [tiling/Platonic comparison](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md), triangular, square and hexagonal tilings give the planar face orders 3,4,6; the tetrahedron gives 3, cube and octahedron give 4, and dodecahedron and icosahedron give 5. The arithmetic cover uses the last branch, not a planar fifth-turn symmetry.

At every depth the radius-two ball has 1+3+6=10 vertices, and there are pentagons (two outer steps, one inner step back, and two spokes). There are no triangles or squares: a cycle using two spokes must use the two rails, and 1 cannot equal ±2 modulo m; four spokes cannot make a simple square; a single rail has length m. The diameter, however, is 2 only for m=5, and is (m−1)/4+2 at subsequent depths. Here is a check in this congruence class, consistent with the [generalized Petersen diameter calculation](https://combinatorialpress.com/article/jcmcc/Volume%20079/vol-079-paper-17.pdf). For least cyclic separation d of the two positions, using both rails needs at least ceil(d/2) horizontal steps, attained by using ±2 and at most one ±1 along the shortest arc. Outer-to-outer distance is min(d,2+ceil(d/2)); cross-rail distance is 1+ceil(d/2). For inner-to-inner it is d/2 at even d, and min((m−d)/2,2+(d+1)/2) at odd d. Taking the maximum at m=4h+1 gives h+2 for h≥2. The local Moore packet persists, not the global diameter condition.

For the literal geometric double cover use Y_k=GP(2·5^k,2), projecting to both X_k and GP(10,2) by position reduction. This is the pullback of the dodecahedral double cover over the Petersen graph: mod 2·5^k is the fiber product of mod 5^k and mod 10 over mod 5, and the same ports are used on both sides.

## 2. Local Laplacian and Smith module

The critical group is the torsion part of the integral Laplacian cokernel. Work over Z₅ and write T for the cyclic shift, R_k=Z₅[T]/(T^m−1), and s=T+T^(−1). In the two-rail presentation the diagonal entries are 3−s and 5−s² and both off-diagonal entries are −1. Elimination using the unit off-diagonal entry presents the same cokernel by the single multiplier
P(T)=(3−s)(5−s²)−1=(2−s)(7+s−s²).
This is the integral analogue of the [two-rail spectral block](https://faculty.nps.edu/pstanica/research/SpectraGPG_AJC_r3.pdf), and the elimination is uniform in k.

Write 7+s−s²=(σ−s)(s−τ), with σ≡2 and τ≡−1 mod 5, the simple Hensel roots. Since R_k mod 5 is supported only at T=1, the τ factor is a unit. Put u=T−1 and c=2−σ; then v₅(c)=1 since the polynomial at 2 is 5 and its derivative is a unit there. Up to invertible factors the remaining multiplier is H=u²(u²+cu+c). Also impose G_k=(1+u)^(5^k)−1. In the free rank-four algebra A=Z₅[u]/(H), its summand uA is identified by multiplication by u with B=Z₅[u]/(u(u²+cu+c)), free of rank three. The other summand is the constant line. The relation G_k=u V_k leaves this constant line free, and the torsion cokernel is B/(V_k).

In B the recurrence u³=−c u²−c u gives u^e∈5^floor((e−1)/2) B for e≥1 by induction. Expand V_k=Σ_(j≥1) binom(5^k,j) u^(j−1). For 1≤j≤5^k the binomial coefficient has valuation k−v₅(j), using the fact that binom(5^k−1,j−1) is a unit (the geometric expansion of (1+z)^(5^k−1) modulo 5). For j≥2, floor((j−2)/2)≥v₅(j), so every term of V_k is divisible by 5^k in B. After division the constant coefficient is one: all j≥2 terms lie in the saturated Z₅-summand uB. Mod 5 the ring is F₅[u]/(u³), so an element with constant one is a unit. Therefore V_k=5^k U_k with U_k a unit, giving **B/(5^k B)** and exactly three equal 5-primary factors. In particular the tree number of X_k has valuation 3k.

## 3. Functorial depth and the dodecahedral carrier

Cover pushforward sums coefficients over each fiber, represented by imposing T^m=1 at the lower depth. The local Laplacian elimination and uA identification commute with that specialization, so on the critical groups it is reduction B/5^(k+1)→B/5^k. The pullback is multiplication by 1+T^m+T^(2m)+T^(3m)+T^(4m). It sends V_k to V_(k+1) as polynomials, hence equals 5U_(k+1)/U_k in B. The inverse limit is B, a rank-three module, and pullback has image 5B/5^(k+1).

For Y_k split T^(2m)−1 into T^m−1 and T^m+1, comaximal over Z₅ since 2 is a unit. The first summand gives X_k. The second is supported mod 5 at T=−1, hence s=−2; there P evaluates to 4, a unit mod 5, so it contributes no 5-primary group. The antipodal pushforward is consequently a 5-primary isomorphism at each depth. This is an actual common graph cover, unlike identifying the level-11 crystalline Hodge line with an étale moving line. The rank-three critical module in particular cannot be passed off as the rank-two T₅E in an absolute-shtuka interpretation.

For comparison the real adjacency gap on X_k closes as 10π²/m². In phase θ the larger eigenvalue is cos θ+cos 2θ+sqrt(1+(cos θ−cos 2θ)²). For m≥25 the second eigenvalue occurs at θ=±2π/m: it decreases on [0,π/2] by monotonicity of the two diagonal entries, and for θ∈[π/2,π] it is ≤1+sqrt(2); the lower band is ≤2. Its Taylor expansion at zero is 3−(5/2)θ²+O(θ⁴). The real gap and the 5-adic critical group expose different changes once the base Moore radius is no longer the diameter.

## Independent replay

Reduce the full ordinary graph Laplacian modulo 5^(k+2), take pivots in increasing 5-valuation, and independently test the diameter and both rail radius-two balls. At m=5,25,125 the nonunit nonzero pivots have valuations (1,1,1), (2,2,2), (3,3,3), with one free direction each, and the diameters are 2,8,33.

```js
function replay(k){
 const m=5**k,n=2*m,M=5**(k+2),mod=x=>(x%M+M)%M;
 const nei=v=>{
  const i=v%m,b=v<m?0:m,d=v<m?1:2;
  return [b+(i+d)%m,b+(i-d+m)%m,i+(v<m?m:0)]
 };
 const L=Array.from({length:n},(_,i)=>{
  const a=new Int32Array(n);a[i]=3;for(const j of nei(i))a[j]=M-1;return a
 });
 function val(a){if(!a)return Infinity;let v=0;while(a%5===0){a/=5;v++}return v}
 function inv(a){let b=M,u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1)throw Error('unit');return mod(u)}
 const nz=[];let zeros=0;
 for(let k=0;k<n;k++){
  let d=Infinity,x=-1,y=-1;
  pick:for(let i=k;i<n;i++)for(let j=k;j<n;j++){
   const v=val(L[i][j]);if(v<d){d=v;x=i;y=j;if(!d)break pick;}
  }
  if(!Number.isFinite(d)){zeros=n-k;break;}
  if(d)nz.push(d);
  [L[x],L[k]]=[L[k],L[x]];
  for(let i=k;i<n;i++)[L[i][k],L[i][y]]=[L[i][y],L[i][k]];
  const p=5**d,h=inv(L[k][k]/p);
  for(let i=k+1;i<n;i++)if(L[i][k]){
   const f=mod((L[i][k]/p)*h);
   for(let j=k+1;j<n;j++)L[i][j]=mod(L[i][j]-f*L[k][j]);
   L[i][k]=0;
  }
 }
 let diameter=0,ball=[];
 for(const a of [0,m]){
  const Q=[a],D=Array(n).fill(-1);D[a]=0;
  for(let i=0;i<Q.length;i++)for(const w of nei(Q[i]))if(D[w]<0){Q.push(w);D[w]=D[Q[i]]+1}
  diameter=Math.max(diameter,...D);ball.push(D.filter(x=>x<=2).length);
 }
 if(String(nz)!==String([k,k,k])||zeros!==1||diameter!==(k===1?2:(m-1)/4+2)||String(ball)!=='10,10')throw Error('audit '+m);
 return {m,nz,zeros,diameter,ball};
}
console.log([1,2,3].map(replay));
```
