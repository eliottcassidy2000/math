# Averaging the shared sum shifts the first divergent six-index moment to four

At 7, the [six-shared-index zero-norm Pollock chart](https://github.com/eliottcassidy2000/math/blob/40c06f68a0639adb41c8ab0b008190913d12fc7f/research/erdos-pollock-shared-seven-sharp-joint-residue-coverage.md) retains a heavy zero-sum fiber: its [conditional third moment](https://github.com/eliottcassidy2000/math/blob/a289c7f40cbc80365d6887657a245bb34f0933f8/research/erdos-pollock-six-shared-zero-sum-collision-moments.md) grows linearly. Now average over the *marked* shared sum as well as the target. The normalized moments at orders two and three converge to **25/14** and **3245/686**. The fourth is **(100040/16807)k+O(1)** mod 7^k. Thus compared with the five-index case the extra slot does remove the divergent second moment; the first divergence in the six-index joint law is at order four. This result keeps Q zero modulo 7^k and samples all admitted input parameters, including nonunit centers.

## Exact local recursion

Write u=(S−8a)/2, let v be half the singleton difference, and subtract the S-dependent constant from the tetrahedral target. The discrepancy polynomial is
```
P_S(u,v)=uv²+(3/16)u³+(7S/32)u²−(7S²/64)u.
```
The map from center to u at fixed S is invertible. Denote the normalized output density at d conditional on S by L_k(S,d)=7^k Pr(P_S=d). For primitive (u,v), the output profile at every depth is A_b=N_b/7, where b=d mod 7 and N=(18,6,9,0,0,9,6). This is the nonsingular primitive partition from the conditional calculation; its reduction is independent of S.

For the nonprimitive branch, put u=7w,v=7z. If S is a unit, P_S/7² is
```
7(wz²+(3/16)w³+(S/32)w²) − (S²/64)w.
```
For every fixed z this is bijective in w over every 7-adic precision: the reduction is linear with nonzero slope and all lifts are regular. Thus its contribution to the normalized density is exactly 1 on 7²|d. If S is not a unit, cubic homogeneity gives P_S(7w,7z)=7³ P_(S/7)(w,z). Consequently for k≥3,
```
L_k(S,d)=A_b
 + 1_{7∤S, 7²|d}
 + 7·1_{7|S, 7³|d} L_(k−3)(S/7,d/7³).
```
The two extra terms have disjoint supports. The joint distribution of (S,N_T) is equivalent to that of (S,d) by a translation within each marked S-row.

## Exact averaged moment law

Let E_q(k) be the average of L_k^q over uniform S,d. Put A_0=18/7. Then for positive integer q,
```
E_q(k)= (Σ_b A_b^q)/7
       + (6/343) [(A_0+1)^q−A_0^q]
       + (1/2401) Σ_(j=1..q) binom(q,j) A_0^(q−j) 7^j E_j(k−3).
```
Indeed the unit branch affects 6/343 of marked target cells, and the nonunit scaling branch affects 7^−4. With E_1=1 the recursion gives the two limiting moments above, with exponentially small errors. At q=4 the coefficient on E_4(k−3) is 1 and the remaining terms tend to 300120/16807, giving the stated linear slope. More generally, for fixed real q≥1, the moment stays bounded for q<4, is Θ(k) at q=4, and is Θ(7^(k(q−4)/3)) for q>4. To see the orders directly, the probability of j successive scaling layers is 7^(−4j); density on a layer ending at step j is O(7^j) and is bounded below by a constant times 7^j for j≥1, since the preceding layer contributed A_0. The limiting growth rate comes from one shared-sum digit plus three discrepancy digits being consumed for each layer.

## Integer replay of the density recursion

```js
const N=[18,6,9,0,0,9,6], mod=(x,q)=>(x%q+q)%q;
for(const k of [1,2,3,4]){
 const m=7**k, inv=Array.from({length:m},(_,i)=>i).find(i=>64*i%m===1);
 for(const S of [0,1,6,7,8,49].filter(S=>S<m)){
  const hits=Array(m).fill(0);
  for(let u=0;u<m;u++)for(let v=0;v<m;v++)
   hits[mod(u*v*v+inv*(12*u**3+14*S*u*u-7*S*S*u),m)]++;
  function scaled(j,h,d){
   if(!j)return 1;
   let a=N[d%7]/7;
   if(h%7){
    if(d%49===0)a+=j>=2?1:1/7;
   }else if(d%343===0){
    a+=j>=3?7*scaled(j-3,h/7,d/343):7**(j-2);
   }
   return a;
  }
  for(let d=0;d<m;d++)if(Math.abs(hits[d]-m*scaled(k,S,d))>1e-6)throw Error([k,S,d]);
 }
}
```
The replay uses the polynomial multiplied by a unit before reducing, keeping all integer computations below 2^53. The proportions remain local; they do not match exact heights.
