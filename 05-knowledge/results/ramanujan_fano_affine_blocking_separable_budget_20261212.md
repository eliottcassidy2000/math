# Binary Fano fixed probes: exact affine blocking and separable budget

**Results.** For q=2^d, d≥1, the smallest set meeting every primitive affine line in (Z/q)^2 has size 3q/2. In the three-mark binary Fano problem at depth E≥3, a fixed bank that completely covers each residue plane's lifts from two individual residue directions costs exactly 7·2^(E−2). Thus any unrestricted bank beating 7q must make at least one plane work by mixing two incomplete direction covers. At E=4, [Lagrange's concurrent certificate](https://github.com/eliottcassidy2000/math/blob/3b615fc235b53a15435c40d7bb050e523cbfaee1/05-knowledge/results/lagrange_binary_fano_exact_depth_four_fixed_probe_budget_20261212.md) rules out all smaller banks; at larger depths the separable lower bound does not rule out savings from mixing.

## Two parity classes on one residue line

Write r=q/2. Given any two of the four point parities, make them (0,0) and (1,0) by an affine change of coordinates over Z/q. The lifts of their common residue line are y=2c+2kx, with c,k in Z/r. The first parity has points (2u,2v), giving graphs c=v−2uk. The second has points (1+2u,2v), giving c=v−(1+2u)k.

Change the parameter square from (c,k) to (c,h)=(c,c+k). The first family becomes
    c=(v−2uh)/(1−2u),
and the second becomes
    h=(v+2uc)/(1+2u).
The red graphs are now horizontal with even slopes, the blue ones vertical with even slopes. The denominators are units. By [Euclid's even-slope square lemma](https://github.com/eliottcassidy2000/math/blob/cb0e96874b65aac9db55fb1359d92755c45d4105/05-knowledge/results/euclid_binary_fano_fixed_probe_lower_via_even_slopes_20261212.md), at least one parity must contain r points: if both contain fewer, restrict to a parity of c with fewer than r/2 red graphs and a parity of h with fewer than r/2 blue graphs; the divided smaller square has the same form. The base r=1 is immediate. No other point parity meets these lines. Since the argument works for every pair of the four point parities, at least three have r points.

For equality, use the three segments
    (2k,0),  (1+2k,2k),  (0,1+2k),   k∈Z/r.
Their base points are (0,0), (1,0), (0,1). Their tangent directions point cyclically from one base point to the next. A residue line through two selected points is transverse to the tangent at one of them. A residue line through the omitted point and one selected point is transverse to the tangent at the selected point. On any transverse segment the linear functional with the right intercept solves a single equation with unit slope in k, so each lift is hit. This proves the exact value for all depths, including q=2.

## Application to the separable Fano bank

In the marked hyperplane problem put q=2^(E−2), so the lifts that control last-digit separation are modulo 2q. A residue direction, sent to e₃, has probes uniquely represented by (2u,2v,1) modulo 2q. A lifted plane through the base point has normal (a,b,2c), with (a,b) primitive, up to normalization by a unit. Its incidence condition is au+bv=−c modulo q. Covering all lifts of one base plane costs at least q probes in this direction, by the q intercepts of any fixed slope. Covering all three base planes through the direction is exactly the affine blocking condition and costs at least 3q/2.

Let a direction be active if it fully covers at least one base plane. If every plane has two independently full directions, at most one direction can be inactive: the line through two inactive directions would have only one possible full direction. With seven active directions the budget is already at least 7q. With six active directions, their total required full-plane incidences are at least 14. Since a direction serves at most three, at least two directions must serve all three (else at most 13). Those two cost the extra q/2 each above the six q baselines. The [Fano matching construction](https://github.com/eliottcassidy2000/math/blob/cb0e96874b65aac9db55fb1359d92755c45d4105/05-knowledge/results/euclid_binary_fano_fixed_probe_lower_via_even_slopes_20261212.md) attains 7q in the separable class.

This distinguishes two neighboring entries in the matrix dictionary: full direction coverage is one all-intercept row certificate; joint coverage is a union condition on two incomplete Boolean incidence matrices. Replacing the union by separate row tests is not justified for the unrestricted problem. A smaller-than-7q bank must have a base plane with at most one fully covering direction, yet pairwise unions still cover all lifts.

## Sources and replay

[Landjev's projective Hjelmslev blocking paper](https://www.aimsciences.org/article/doi/10.3934/amc.2007.1.65) studies the related line-intersection problem over chain rings; the affine chart and stronger residue-span requirement are explicit above. [Boev and Landjev's affine blocking paper](https://www.ceeol.com/search/article-detail?id=465132) reports the corresponding value 6 over the ring of order four. The proof here is self-contained for Z/2^d, including the change of coordinates from odd/even slopes to Euclid's even/even setting. For the fixed-versus-responsive distinction, compare the archive's [short fixed Pollock centers](https://github.com/eliottcassidy2000/math/commit/b6895b61c265d5f697773d94d61c62a4e964fb6e) and [transverse probe curves](https://github.com/eliottcassidy2000/math/blob/b9654a58ac6ad42a86a9dcb7ba0e3ffacf885dca/05-knowledge/results/riemann_wild_hyperplane_fixed_transverse_probe_curves_20261212.md). No identification with an absolute shtuka is made.

Replay exhausts 65,552 subsets at q=2 and q=4 (4 and 64 minimum affine banks, respectively), and checks 12,285 point–normal values for the explicit banks through q=64.

```js
function replay(){
 let subsets=0, incidence=0;
 const minima=[];
 for(const q of [2,4,8,16,32,64]){
  const normals=[...Array.from({length:q},(_,i)=>[1,i]),...Array.from({length:q/2},(_,i)=>[2*i,1])];
  const q2=q/2;
  const bank=Array.from({length:q2},(_,k)=>[[2*k,0],[1+2*k,2*k],[0,1+2*k]]).flat();
  for(const [a,b] of normals){
   const cover=new Set(bank.map(([x,y])=>(a*x+b*y)%q));
   incidence+=bank.length;
   if(cover.size!==q)throw Error('affine lift');
  }
  if(q>4)continue;
  const pts=Array.from({length:q*q},(_,k)=>[k%q,k/q|0]);
  const masks=normals.flatMap(([a,b])=>Array.from({length:q},(_,c)=>pts.reduce((m,[x,y],i)=>m|((a*x+b*y)%q===c?1<<i:0),0)));
  let minimum=q*q,count=0;
  for(let S=0;S<2**pts.length;S++){
   subsets++;
   if(!masks.every(m=>m&S))continue;
   const n=S.toString(2).replaceAll("0","").length;
   if(n<minimum){minimum=n;count=0;}if(n===minimum)count++;
  }
  if(minimum!==3*q2)throw Error('minimum');minima.push({q,minimum,count});
 }
 return {subsets,incidence,minima};
}
console.log(replay());
```
