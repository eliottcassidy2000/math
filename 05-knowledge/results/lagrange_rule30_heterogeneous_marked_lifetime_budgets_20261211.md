# Rule 30 extreme lifetimes with site-by-site budgets

**Proved, fair IID initial row.** Take any finite set I of integer sites and any deterministic integers k_i≥1. Write p_i=2^(−k_i), λ=Σ_i p_i and B=Σ_i p_i/k_i. Record at site i nothing if its extreme left-moving flip dies before k_i, and the exact excess T_i−k_i otherwise. The entire labeled, fully marked configuration has total variation distance at most C B from independent Bernoulli(p_i) sites with independent geometric excess marks, with tail 2^(−x) at integer x≥0. Its total number W of occupied sites satisfies
```
dTV(W, Poisson(λ)) ≤ C min(1,1/λ) B.
```
An empty set is trivial. The point here is the **sum of local errors**, rather than λ/min_i k_i. A sparse low-threshold part need not set the accuracy elsewhere. This refines the [homogeneous marked theorem](heraclitus_rule30_full_marked_poisson_lattice_20261211.md) and [uniform minimum-threshold scalar estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796963603378919).

## Proof

Write E_i(L)={T_i≥L}. By [the directional cutoff](https://github.com/eliottcassidy2000/math/commit/9ae3a976bd9a78c13d4e1b2dc3e83d8a215144cc), for j−i=2d>0,
```
P(E_i(L),E_j(R))=2^(2q−L−R) P(E_0(q),E_(2d)(q)), q=min(R,L+d).
```
Odd gaps give the product exactly. For R≥d, the d spare labels always bound the joint probability by 2^(−L−d). If d≤q/8, the [strip kill bound](kaczynski_rule30_extremes_quantitative_overlap_20261211.md) improves this to C·2^(−L−d) exp(−c q/2^d), since 2^(q−R)≤1.

Use marked indicators X_(i,l)=1{T_i=l}, l≥k_i. Their determining intervals in the initial row are [i−1−2l,i−1], including the failed gate. Give each indicator a dependency neighborhood of all intersecting intervals, including its own. At sites i<j, sum over marks in intersecting intervals: only the right length is restricted, by r≥ceil((j−i)/2). The products of the marginal probabilities sum exactly to
```
2^(−k_i) 2^(−max(k_j,ceil((j−i)/2))).
```
For odd gaps the joint sum equals that product. For even gaps the joint sum is exactly P(E_i(k_i),E_j(max(k_j,d))). The own-site product term sums to p_i², and distinct marks at one site are mutually exclusive.

To bound the even-gap joint sums, split directed pairs i<j into two regimes.

* If k_j≥k_i/2, charge the pair to i. In the cutoff q≥k_i/2, so for d≤k_i/16 the joint sum is at most C p_i 2^(−d) exp(−c k_i/2^(d+1)). Summing on the dyadic grid costs O(p_i/k_i). For d>k_i/16 the spare-label tail has the same bound (enlarging the constant to cover small k_i).
* If k_i>2k_j, charge to j. Here p_i≤p_j², so summing the crude product p_j²2^(−d) over all d≥1 costs at most p_j²≤p_j/k_j. No regularity or ordering of thresholds is needed.

For marginal products at any gap h, in the first regime the sum charged to i is O(p_i (k_i+1)2^(−k_i/2)). Indeed there are at most ceil(k_i) gaps before ceil(h/2) overtakes k_i/2, then a geometric tail. In the second regime charge to j and sum O(p_j²(k_j+1)p_j). Both are bounded by the corresponding O(p/k) charge. This also covers the odd joint sums and the own-site term.

Thus the two dependency sums b1,b2 of [Arratia–Goldstein–Gordon, Theorems 1–2](https://doi.org/10.1214/aop/1176991491) are O(B), with b3=0. The multivariate theorem applies first to finite mark truncations, then to all marks; for each fixed finite I, the probability discarded tends to zero by the marginal geometric tail. Replacing independent Poisson mark coordinates of means P(T_i=l) with a single Bernoulli(p_i) occupied site drawing a mark from the normalized intensity costs O(Σ p_i²) in total: couple the Poisson site total with the Bernoulli and use the same mark when the total is one.

For the scalar count use X_i=1{T_i≥k_i}, whose determining interval is [i+1−2k_i,i−1]. In an intersecting i<j pair the distance h obeys h≤2(k_j−1), so the scalar joint/marginal terms are among the same bounded sums above, without the extra failed-gate mark. The scalar Stein factor gives the stated min(1,1/λ). This argument does not claim that scalar counts inherit the stronger factor merely by projecting the marked approximation.

## Mixed-height stress test

Put one site at k=ceil(log₂ m), and 2^m distinct sites at k=m. Regardless of site positions, λ≈1 and B=O(1/m), versus O(1/log m) from the minimum-height bound, or O(2^m/(m log m)) from lowering all mark thresholds before thinning. If the thresholds may depend on their own unresolved gates, the assertion does not follow: choosing k_i=2 when its first gate is 0 and k_i=1 otherwise gives hit probability 1/4, although the expected putative intensity is 3/8. No single-1 seed or optimal rate assertion is made.

The replay checks the mark-intersection cutoff and joint bounds over 192 heterogeneous pairs (3,866,748 finite rows, counting repetitions). It is not a numerical substitute for the strip survival estimate.

```javascript
let pairs=0, seeds=0, odd=0, peel=0;
function count(h,L,R) {
  const lo=Math.min(-2*L+1,h-2*R+1), hi=h-1, w=hi-lo+1;
  let n=0;
  for(let x=0;x<2**w;x++){
    let v=x, ok=true;
    for(let t=0;t<Math.max(L,R);t++){
      if((t<L && ((v>>(-1-2*t-lo))&1)) ||
         (t<R && ((v>>(h-1-2*t-lo))&1))){ok=false;break;}
      v=v^((v>>>1)|(v>>>2));
    }
    if(ok)n++;
  }
  seeds+=2**w;
  return n/2**w;
}
for(let h=1;h<=8;h++)for(let L=1;L<=4;L++)for(let R=1;R<=6;R++){
  const d=h/2, r=Math.max(R,Math.ceil(h/2));
  const joint=count(h,L,r);
  if(h%2){if(joint!==2**(-L-r))throw Error("odd");odd++;}
  else {
    const q=Math.min(r,L+d);
    if(joint!==2**(2*q-L-r)*count(h,q,q))throw Error("cutoff");
    if(joint>2**(-L-d))throw Error("spare");
    if(R<d){if(joint!==2**(-L-d))throw Error("remote mark");peel++;}
  }
  pairs++;
}
console.log({pairs,seeds,odd,peel});
```

## Archive bridges

* The [native ROOT Collatz clock](https://github.com/eliottcassidy2000/math/commit/b7884ac80b47ef6c3bf8b1fd9dcb665ca1e2ce0a) distinguishes heterogeneous extreme sources rather than charging all observations the worst source's cost. The tail there is power-law, not the fair-row geometric tail here.
* [Sidon overlap obstruction](https://github.com/eliottcassidy2000/math/commit/6e77287a48f4a840f890d0bc17e84ee24a561b0e): overlap is a shared-coordinate condition, not simply closeness; here the right interval's length alone determines whether it can reach the left interval.
* The [packed moving-boundary test](https://github.com/eliottcassidy2000/math/commit/06b5805cb1bc56de42c19ab78e37db42393757e7) retains just the finite bits that can affect a right-edge test. Determining intervals play the analogous role here; neither calculation lets discarded bits feed back causally.
