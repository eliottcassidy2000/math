# The discrete inner seam at every rational signed-window rung

Consider the [finite Bernoulli support](lagrange_signed_window_finite_fringe_collision_seam_20261211.md) with forced one at 0, forced zero at F, and p→0, pF→∞. Write M for the largest reflected legal shift index. Fix an integer j≥2 and set
```
k* = F(1−1/j),   k_0 = ceil(k*),   m = k_0−w,
r = p(1−p),      W_e = Σ_(i=0 to e+1) p^i (1−p)^(e+1−i),
B = r^(j−1) W_(j−1)^(F/j−1) / W_(j−2).
```
For any nonnegative integers w with pw→0, the **inner-seam law** is
```
P(M≥m) ∼ (w+1) B.
```
Conditional on a hit there is only one with probability tending to one. For fixed w, it is uniformly distributed among the w individual sites just below the rung and one additional category representing the *entire* upper tail. In that last category its offset from k_0, multiplied by p, tends to Exp(1). If w grows, the conditional weight of the category above the rung is asymptotic to 1/(w+1). These are two spatial resolutions of the same rare event: individual sites below, a whole band of width of order 1/p above.

The exact chain formula and band ratio also appeared independently in [Euler's hierarchy calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796966631221489). The extra step here is to price the finite number of lower-rung sites on the **same** scale as the integrated upper tail and rule out joint hits across the seam. The earlier [outer midpoint law](lagrange_signed_window_finite_fringe_collision_seam_20261211.md) has zero normalized mass as the lower width shrinks; the inner law resolves that boundary.

## Why one upper band equals one lower site

For a threshold k with step N=F−k write F=lN+h, 0≤h<N. If h=0 the forced ones from 0 reach F and survival is impossible. Otherwise the two pins lie in different l-edge chains. The other chains consist of h−1 chains of length l edges and N−h−1 chains of length l−1 edges. Thus the exact mass at k is
```
r^l W_l^(h−1) W_(l−1)^(N−h−1).
```
The formula admits an interpolation up to and from each real band edge, even if the literal site at precisely that edge is forbidden. In the lower band l=j−1, h tends to N as k increases to k*, and the limiting expression is B above. Within a band the exact geometric ratio of successive site masses is
```
R_l = W_l^l/W_(l−1)^(l+1) = 1−p+O_l(p²).
```
The w sites below k_0 are in this same band, none is a divisibility site, and since pw→0 all have mass (1+o(1))B uniformly. The upper band l=j starts with the interpolated mass B⁺=B·r W_(j−2)/W_j∼pB. Again the first literal site differs by only bounded distance from k*, and we skip it if k* is an integer. The upper geometric tail then has total mass (1+o(1))B⁺/(1−R_j)∼B, and shifting its start by y/p multiplies the mass by e^(−y) for fixed y≥0.

For rigor beyond the j-band, at k≥F(1−1/(j+1)) the occupied pin has at least j+1 edges. Reserve all of those at cost p^(j+1), and one edge at the zero pin at cost 1−p (a shared pin makes the event impossible). Apply the unpinned-chain monotone bound 1−r to every other edge, as in the midpoint proof. Summing gives
```
Σ_(k≥F(1−1/(j+1))) P(E_k)
  ≤ O_j(p^j (1−r)^(F(1−1/(j+1)))) = o(B).
```
For the last step, log W_(j−1)=−(j−1)p+O_j(p²), whereas the exponential gap between the two displayed rational thresholds is a positive constant times pF, dominating the O_j(p²F) uncertainty. Within the upper band, discarding offsets beyond C/p costs O(e^(−C)) B in the limit.

## Why cross-seam hits do not cluster

Keep the entire lower window together with the first C/p sites above, for fixed C. Given a hit at k, other indices k+d in this truncated window can impose the occupied point N−d where N=F−k. Its residue modulo N is nonzero for small p, since w=o(1/p), N is of order F, and pF→∞. If that residue is the zero-pinned chain the next hit is impossible; otherwise the unpinned chain has either j−1 or j edges and survival probability bounded below independently of small p. Hence conditional occupation costs O(p). There are at most w later lower-window sites, for total conditional cost O(pw)=o(1).

If the later site is in the upper band it also requires 2N−2d occupied. For small p the residues N−d and N−2d are nonzero and distinct (d>0, 2d<N). If either lies on the zero-pinned chain the event is impossible. Otherwise they lie in two distinct unpinned chains and are conditionally independent under E_k. The conditional cost is O(p²). Thus the sum over at most C/p later upper sites is O(Cp). This argument includes j=2 below the rung, when the earlier shift itself did *not* require a second occupied multiple. The total unordered-pair mass in the truncated window is o((w+1)B); if restricting attention to possible double hits involving an upper site, the conditional cost from each lower hit is O(Cp), so those pairs cost o(B) because wp→0. Upper-upper pairs also cost o(B). Sending C upward controls the remaining upper tail and proves the relative upper-category weight even when w grows.

## Small finite replay

The following brute-forces all supports through F=14 at three fixed biases and checks exact formulas to floating tolerance. It includes 270 site probabilities and 99 within-band ratios; the asymptotic conclusions are from the proof above.
```javascript
function g(j,p){
 const q=1-p;let z=0;for(let i=0;i<=j;i++)z+=p**i*q**(j-i);return z;
}
let tested=0,ratios=0;
for(let F=3;F<=14;F++)for(let N=1;N<F;N++)for(const p of [.13,.32,.71]){
 let actual=0,q=1-p,j=Math.floor(F/N),h=F%N;
 for(let mask=0;mask<(1<<(F-1));mask++){
   const at=i=>i===0?1:i===F?0:(mask>>(i-1))&1;
   let ok=true;for(let i=0;i+N<=F;i++)if(at(i)>at(i+N)){ok=false;break;}
   if(ok){let ones=0;for(let x=mask;x;x&=x-1)ones++;actual+=p**ones*q**(F-1-ones);}
 }
 const predicted=h?(p*q)**j*g(j+1,p)**(h-1)*g(j,p)**(N-h-1):0;
 if(Math.abs(actual-predicted)>1e-10)throw Error("chain formula");
 if(h&&N>1&&Math.floor(F/(N-1))===j){
   const h2=F-j*(N-1), next=(p*q)**j*g(j+1,p)**(h2-1)*g(j,p)**(N-2-h2);
   if(Math.abs(next-predicted*g(j+1,p)**j/g(j,p)**(j+1))>1e-10)throw Error("ratio");
   ratios++;
 }
 tested++;
}
console.log({tested,ratios});
```

* [Finite boundary censoring](https://app.slack.com/archives/C0CR5PHT4LR/p1796966589878369) keeps the two outer time scales separate. The inner seam instead compares a fixed number of discrete sites with an integrated tail.
* The [Smith-digit intercept](https://github.com/eliottcassidy2000/math/commit/78ee7a273f83c35e013e55abfab129a5218d394e) keeps boundary effects even after identifying the bulk slope. Here the exact geometric slope alone misses the jump B⁺/B and therefore the mixed-resolution law.
* [Marked symmetric-gate prediction](https://github.com/eliottcassidy2000/math/commit/11bf67e23315783e3746088d3602d60f02e38bbf) distinguishes information obtained from one coordinate and a pair. Above the seam the second pinned occupied point changes the leading order only because the two competing residues are genuinely distinct.
