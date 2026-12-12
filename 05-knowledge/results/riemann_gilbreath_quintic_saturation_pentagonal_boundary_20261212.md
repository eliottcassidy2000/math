# A saturated quintic has a pentagonal obstruction and a sharper stability scale

2026-12-12. [Higher interaction programming](https://github.com/eliottcassidy2000/math/commit/31822b56516424ad59181e3de6fe906c1f894c9d) describes the interior, and [the parity-cut face](https://github.com/eliottcassidy2000/math/commit/c3fa4d2a6c46a21a20bd2caa1e89c3b5d064ab45) describes the saturated pair projection. Here the five-mark face has an explicit obstruction invisible to **every four-mark subbank**, and its separating inequality has a sharp near-saturation law. The prime-by-prime mechanism is different from generic pair leakage: dropping a fifth match buys only a third-order increase in the separating pair functional.

## Scope and local coefficients

Take five independent invisible switches, with all ten optional mark positions distinct and a common admissible background of m selected sites in each branch, including a shared fixed mark. Add five far sites on the right, neutralizing primes <=P by matching that shared fixed mark. Take P beyond the whole original site's diameter and the total point count, so every larger prime distinguishes the original marks and cannot obstruct admissibility. Work with the closure of nonconstant Walsh coefficients of the change in **log** singular-series weight as the far sites range over such CRT placements. This is an arithmetic-weight result, not an occurrence claim for prime tuples. The choices of shared far sites still leave the full future difference array identical among branches of each bank.

At a prime p>P, let s be the number of bits hit at exactly one of their two possible residues. If both alternatives of a bit are hit, exactly one collision is always present and is absorbed into a constant. Far-site repeats and overlaps with fixed marks also change only the constant number of extra residues. Thus the local branch-dependent log factor is

    log(p−m−L+h),    s<=L<=5,

where h counts successes among the s active bits, and L is the constant net site addition before those successes. At a full hit s=L=5; write f(u)=log u and u_p=p−m−5. If the desired sign of each hit is eps_i∈{−1,1}, the degree-j full-hit coefficient on J is

    (-1)^(j−1) b_(p,j) ∏_(i∈J) eps_i,
    b_(p,j)=2^(−j) E |Delta^j f(u_p+H)|,
    H ∼ Binomial(5−j,1/2).

This is obtained by conditioning on the other bits and taking j signed differences. The sign follows by integrating the j-th derivative of log on a unit cube. In particular, let a_p=b_(p,5)=Delta^5 f(u_p)/32 and b_p=b_(p,2), and set A=∑_(p>P) a_p, B=∑_(p>P) b_p.

A saturated positive quintic coefficient A forces all p>P to take full hits with ∏eps_i=+1. More precisely, in any sequence of placements approaching A, every fixed prime is eventually saturated since a nonmaximizing contribution loses at least its strictly positive a_p. The degree>=2 tails are uniformly absolutely summable, by the local difference formula (even for partial hits). Thus one may pass from finite prescriptions to closure without uncertainty about higher coefficients.

At saturation every individual degree-j projection is exactly the convex hull of the sign monomials above, scaled by ∑ b_(p,j), for j>=2 and sufficiently late P. For the converse to the convex-hull inclusion, prescribe a sign vertex per prime and use its barycentric weight as a spending account. The largest remaining account can always accept the next b_(p,j), since a late prime's item is less than 1/16 of the inclusive remaining tail (b_(p,j) is asymptotic to (j−1)!/(2^j p^j)). Finite CRT realizes the prescriptions by putting the far sites into the selected optional residues; heavier primes contribute a vanishing uncontrolled tail of each degree>=2. This argument gives each homogeneous projection separately, **not** arbitrary simultaneous combinations of those projections. At degree four the sign monomials are the five complementary singleton signs, since ∏eps_i=1; this gives the even parity demicube.

## Every quartet accepts a pair table that the pentagon rejects

At saturation define normalized pair distances d_ij=(1+c_ij/B)/2, with c_ij the pair Walsh coefficient. Locally c_ij/b_p=−eps_i eps_j, so d is a cut metric (one if its two signs differ). For five signs, reversing all signs changes their product but preserves the cut. Hence the attainable d form the full five-point cut polytope.

Split the five indices into groups of sizes 3 and 2, and propose d_ij=2/3 within a group and 1/3 across groups. Every quartet restriction is a legal mixture of cuts:
- In a 3+1 quartet, isolate one of the three majority vertices with equal probability.
- In a 2+2 quartet, take the empty cut with probability 1/3 and each of the two inequivalent balanced cuts having one member from each group on either side with probability 1/3.

Any such quartet cut extends to a sign choice of prescribed product by selecting the fifth sign. But the complete table violates the pentagonal inequality. Put w=(1,1,1,−1,−1). For any cut S,

    ∑_(i<j) w_i w_j d_ij = (∑_(i∈S) w_i)(1−∑_(i∈S) w_i) <= 0,

where the sum in parentheses is an integer. The proposed table gives 2/3, so it cannot occur even in closure. It is the largest possible positive gap against this inequality among tables passing all three-point cut tests. To see this, symmetrize within the two groups; write a,b for the two within-group distances and c for the cross-distance. The conditions include a<=2/3, a,b<=2c. If c<=1/3, then 3a+b−6c<=2c<=2/3; if c>=1/3, then 3a+b−6c<=2−4c<=2/3.

## Sharp quantitative pentagonal leakage

Drop the exact saturation condition and allow positive quintic deficit at most delta. Let

    E(delta) = sup [ ∑_(i<j) w_i w_j c_ij − 2 B ]

over the resulting reachable closure. Here 2B is precisely the maximum of the functional on the saturated face. As delta decreases to zero,

    E(delta) ∼ (2/sqrt(3)) sqrt(delta / log(1/delta)).

For a prime with s active bits, the largest possible signed pair sum at given local pair magnitude b is [(s−min (∑ w_i eps_i)^2)/2]·b: expand the square on the active subset. The magnitude is
     
    b(s,L) = (1/4) E_(H∼Bin(s−2,1/2)) [−Delta² f(p−m−L+H)]      (s>=2),

maximized at L=5 because −Delta² log decreases with its argument. With s=5 the pair maximum is 2b_p regardless of quintic sign, and one can attain that value with positive quintic sign by global sign reversal. With s<=3 the maximum is at most b(s,5), less than 2b_p for all late primes, since the ratio tends to one. The only positive excess is at s=4, and its maximum is

    e_p = 2(b(4,5)−b(5,5))
        = (1/4) E_(H∼Bin(2,1/2)) Delta³ log(u_p+H)
        ∼ (1/2)p^(−3).

This partial hit costs exactly a_p∼(3/4)p^(−5) in quintic deficit. It is attainable: use four distinct marked optional residues, choose their signs to cancel ∑ w_i eps_i on those four bits, and send the fifth far site to a fresh residue. This makes L=5 and gives no quintic contribution. At primes not spent this way, choose a saturated maximizer. These choices can all be approximated by finite CRT and uniform tail control. Thus the optimization is a one-dimensional prime knapsack with item cost a_p and benefit e_p; nonpositive local excess cannot improve it.

The ratio e_p/a_p is eventually strictly increasing: these finite log differences are analytic in 1/p after cancellation of the leading log p, and their ratio starts (2/3)p²+O(p) with the corresponding differentiated asymptotic. The fractional knapsack upper bound therefore takes the largest primes first, with at most one fractional item. An actual tail already matches it asymptotically, since an item at the cutoff has negligible size relative to the corresponding tail sum. By the prime number theorem, for cutoff X those two tails are (3/16+o(1))/(X⁴ log X) and (1/4+o(1))/(X² log X), respectively. Eliminate X to obtain the displayed constant. In particular the five-mark obstruction is more stable than a generic degree-two displacement obtained by discarding an arbitrary nonsaturating tail: the pentagonal inequality only pays out at order p^(−3), not p^(−2).

Archive connections:
- [Four-bit demicube polar](https://github.com/eliottcassidy2000/math/commit/01aa7ef74f770903cba8245f112c59b65c7e1be7): parity-filtered sign vectors can form an exact convex body even when lower observations are not complete. Here the body comes from allocating prime weights, not from a Hadamard completion problem.
- [Erdős #23 pentagon boundary cuts](https://github.com/eliottcassidy2000/math/commit/de445e913485f8a9c0ac93d7d4684406ad5f9d63): a cut on five marked sites is an actual joint choice, not five independent local readouts. Here its hypermetric inequality gives the fifth-way obstruction.
- [Platonic face-cycle read-bank parity](https://github.com/eliottcassidy2000/math/commit/4f305741a72d258e329852e8b3357a0709f333d5): distinguish the signed face constraints from their coordinatewise shadows. The tetrahedron at three marks and the pentagonal cut constraint at five are literal finite convex geometry, not an identification with a global arithmetic shtuka.

The replay checks the 16 saturated cuts and all five four-mark witnesses exactly.
```js
function checkPentagon(){
 const n=5,c=[1,1,1,-1,-1],E=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,h)=>[i,i+h+1])).flat();
 const d=(i,j)=>c[i]===c[j]?2:1;
 let mx=-Infinity, odd=0;
 for(let b=0;b<32;++b){
  const x=c.map((v,i)=>1-2*((b>>i)&1));
  if(x.reduce((u,v)=>u*v,1)!==1)continue;
  ++odd;mx=Math.max(mx,E.reduce((t,[i,j])=>t+c[i]*c[j]*(x[i]!==x[j]),0));
 }
 const gap3=E.reduce((t,[i,j])=>t+c[i]*c[j]*d(i,j),0);
 if(odd!==16||mx!==0||gap3!==2)throw Error("pentagonal");
 for(let drop=0;drop<5;++drop){
  const A=[0,1,2,3,4].filter(i=>i!==drop),plus=A.filter(i=>c[i]===1),minus=A.filter(i=>c[i]===-1);
  const C=plus.length===3?plus.map(i=>1<<i):[0,(1<<plus[0])|(1<<minus[0]),(1<<plus[0])|(1<<minus[1])];
  if(E.filter(([i,j])=>i!==drop&&j!==drop).some(([i,j])=>C.filter(s=>((s>>i)^(s>>j))&1).length!==d(i,j)))throw Error("local");
 }
 return {saturatedCuts:odd,maximum:mx,witnessNumerator:gap3,denominator:3};
}
console.log(checkPentagon());
```
