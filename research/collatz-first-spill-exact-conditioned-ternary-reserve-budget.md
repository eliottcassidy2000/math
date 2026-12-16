# First-spill budgets with the ternary valuation fixed

This refines the [unconditioned optimal odd budget](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md) using the [sharp stable-shadow exclusion and coefficient floor](https://github.com/eliottcassidy2000/math/blob/3f4fb10f0925cfff048595d5544bd057c329f936/research/collatz-first-spill-sharp-k10-stable-shadow-boundary.md).

Fix k≥10 and an **exact** valuation v=v₃(m), writing m=3^v u where u is a positive ternary unit and m≡1 mod8. As before let x=8^k m−5 and y=(9^k m−5)/2. The odd parent on the fresh incoming edge is 3^h u−2 with h=2k−1+v. Take any shadow path in magnitudes from 2 to N with exactly h odd inversions, stopping just after the h-th odd inverse, and let L be its total step count. Define the effective shadow length and the positive tail budget by

    E(h)=min (L+[N≡1 mod 3]),
    d(k,v)=min { d≥0 : (2/3)^d 2^E(h) < 8^k 3^v }.

The exact eventual minimum number of odd moves in a fresh smaller rival is **2k+v+d(k,v)**. No sufficiently large unit u with the required dyadic guard can have fewer odd steps. There is an explicit progression of such units attaining the minimum. The extra slot in E is necessary when that shadow path leaves the wrong terminal digit. It is an even step, not another odd charge.

## Why the one-slot charge is exact

At the checkpoint the lifted positive integer is z=2^L u−N. If N≡1 mod3, z+1≡2^L u is a unit, so the next inverse cannot be odd. The route must take an even inverse first. Otherwise no such expense is forced. Write η=[N≡1 mod3]. After taking the mandatory extra even if η=1, the next height register is

    z_η+1 = 2^(L+η) u − 2^η N + 1.

All remaining even inverses only increase this register, whereas each odd inverse multiplies it by 2/3. By the telescoping shadow estimate N≤2·2^L/[3^h P(h)], where P(h) is the product from the unconditioned note, the post-gate register is at least

    2^E(h) [u−2/(3^h P(h))] + 1.

The bracket is positive; for example the all-length uniform bound N≤2e^14·2^L/3^h gives an even cruder positive lower bound at h≥19. Combining with the stable-shadow theorem rules out early termination and any smaller odd budget for large u, uniformly over words. There is no equality slope at d=0 because the coefficient floor gives 2^E≥3^h>8^k3^v. At d≥1 equality is impossible by prime factorization.

For sharpness, choose a minimizing shadow and take exactly the marked even gate. Prescribe

    2^(L+η) u ≡ 2^η N−1 mod 3^d(k,v).

Its right hand side is a ternary unit in **both** cases: for η=0 this is the definition of the uncharged branch, and for η=1 it reduces to 1. Thus it forces u to remain a unit. CRT joins it to 3^v u≡1 mod8. Each of the d subsequent odd inverse steps can now use valuation one, and the exact height register contracts below 8^k3^v u−4 for all sufficiently large lifts. This provides the attaining fresh rival while spending precisely the prescribed reserve, not a nearby lift with extra ternary depth.

The surcharge is not a cosmetic choice of coordinates. At odd shadow depth 8 the shortest length is 18 and all such minimizers have N≡1 mod3. The first uncharged possibility requires length 20, so the true effective length is 19, attained by paying the even gate. At depth 25 the first length-49 minimizer can end at 1381≡1, but another length-49 minimizer ends at 1365≡0, so the optimized gate is free. Distinguishing *some* marked shortest path from the full endpoint fiber matters.

## An immediate improvement to the asymptotic lower remainder

The all-length coefficient floor gives 2^E≥3^h in the exact formula, and the direct height bound does the same before taking any large-u limit (up to a uniform bounded endpoint correction). Consequently the lower bound for the spill is now

    2k + v + [log(9/8)/log(3/2)]k − O(1),

not merely 2k+v plus the same linear term minus O(log k). For example after the h-th odd inversion the positive register is at least 3^h u−2e^14+1, using the uniform debt bound and the coefficient floor. Since h≥19 this exceeds a fixed positive fraction of 3^h u. An actual smaller source requires the remaining odd inversions alone to absorb the resulting factor (9/8)^k/3. This is still about the first spill, not about later joins on the same orbit.

At k=10 the exact eventual odd budgets for v=0,…,12 are

    34,36,38,39,41,41,43,43,46,46,48,50,50.

## Replay

```js
function opt(h,uncharged){
 for(let L=h;;L++){
  function visit(N,i,rest){
   if(i===h)return (!uncharged||N%3n!==1n)?N:undefined;
   if(N%3n===0n)return;
   const first=N%3n===1n?1:2;
   for(let a=first;a<=rest-(h-i-1);a+=2){
    const hit=visit(((N<<BigInt(a))+1n)/3n,i+1,rest-a);
    if(hit!==undefined)return hit;
   }
  }
  const hit=visit(2n,0,L);if(hit!==undefined)return [L,hit];
 }
}
if(opt(8,false)[0]!==18||opt(8,true)[0]!==20||
   opt(25,false)[1]!==1381n||opt(25,true)[1]!==1365n||
   opt(25,true)[0]!==49)throw Error("terminal gate");
let depths=[];
for(let v=0;v<=12;v++){
 const h=19+v;
 const E=Math.min(opt(h,false)[0]+1,opt(h,true)[0]);
 let d=0;while(2n**BigInt(E+d)>=8n**10n*3n**BigInt(v+d))d++;
 depths.push(20+v+d);
}
if(depths.join()!=="34,36,38,39,41,41,43,43,46,46,48,50,50")throw Error("depths");
```

Archive draws: [Neményi's blind pressure chart](https://github.com/eliottcassidy2000/math/blob/ffe266e597ce47f988caccbf0c582e3da721ea8f/05-knowledge/results/pollock_nemenyi_parabola_blind_pressure_20261208.md) motivates keeping the component invisible to a scalar minimization; the [Golay 55|34 symmetry seam](https://github.com/eliottcassidy2000/math/blob/ffe266e597ce47f988caccbf0c582e3da721ea8f/05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md) distinguishes a cell winner from the surviving affine orbit; the [Berggren word boundary](https://github.com/eliottcassidy2000/math/blob/ffe266e597ce47f988caccbf0c582e3da721ea8f/05-knowledge/results/pythagorean_counts_natural_boundary_20261019/TERNARY_COUNTS_NATURAL_BOUNDARY.md) suggests treating the first legal branch charge separately from later growth.
