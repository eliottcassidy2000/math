# Exact cost of gluing canonical palettes across an actual Darby role-swap star

2026-12-12. Uses [Euclid's induced two-cone overlap on the actual ordinal host](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md). The d shared edges are links of the first cone and spokes of the second. The canonical laws are [Fermat's mixture giving 28/43 on each isolated cone](https://github.com/eliottcassidy2000/math/blob/234e8264a2709091e7c0a2d72f70a2869ed48af5/05-knowledge/results/fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md).

**Result.** For the entire d-edge shared star, the total variation distance of the two prescribed laws tends to **6/43**. The minimum expected fraction of shared edges on which the two local prescriptions disagree, over *all couplings of those laws*, tends to **7/129** and is bounded above by 7/129 at every d. Deleting every disputed retained copy gives a genuinely glued triangle-free law on the actual induced union with uniform retention at least **161/258 ≈ 62.40%**. This is a sharp coupling cost for canonical proposals on this star, not a claim about optimal unrestricted palettes on the union or on all Darby Γ₁. [Erdős #592](https://www.erdosproblems.com/592) remains open.

## The shared interface is a Bernoulli mixture

Use missing bits. Choose K=3 or 4 with probabilities 27/43,16/43. Conditional on K and pivot tag z in the first cone, each shared link is missing if the common old spoke is retained and the other spoke is retained. If the old tag at label 1 is below z, no marked link is missing. Otherwise, independent last tags give missing rate z/K. In the second cone, conditional on its terminal tag z, the missing spokes have rate (z−1)/K and independent starts. Thus each star law is exchangeable and has i.i.d. bits conditional on a random rate. Let ν_L and ν_S be their rate laws. The signed difference is exactly
```
ν_L−ν_S = (2δ_0 − δ_(1/2) − 3δ_(2/3) − 2δ_(3/4) + 4δ_1)/43.
```
All atoms at 1/4 and 1/3 cancel. This single signed measure determines both cost metrics, but the metrics are not the same.

## Exact probability of any disagreement

Both laws are uniform on bit strings with fixed Hamming weight, so their total variation distance equals that of the two binomial mixtures of counts. In the signed difference, every interior count 1,…,d−1 has negative mass, while counts 0 and d have positive mass for d≥2. Hence the optimal event distinguishing the two laws is *all retained or all missing*. Its positive mass gives the exact total variation
```
[6 − 2·(1/2)^d − 3·((1/3)^d+(2/3)^d) − 2·((1/4)^d+(3/4)^d)]/43.
```
At d=2 this is 31/516, agreeing with Euclid. Thus at most 37/43 of the outcomes can give perfect agreement on a growing star in the limit. A fixed arbitrary glued law cannot have both cone marginals closer in total variation than half this distance to their prescribed marginal laws.

## Exact cost per edge and a glued law

For any coupling of the star bit strings, their number of disagreements is at least the absolute difference of their missing counts. Conversely take a monotone quantile coupling of the two counts and choose a common independent uniformly random permutation of the d positions. Mark the first N_L and N_S positions missing. This gives the correct uniform conditional laws and makes the Hamming cost precisely |N_L−N_S|. Thus the optimum average normalized cost is the one-dimensional transport distance w_d between the two laws of N/d. If F_(d,t)(k) is the CDF of Bin(d,t), then
```
w_d = 1/(43d) · Σ_(k=0)^(d−1)
      |2 − F_(d,1/2)(k) − 3F_(d,2/3)(k) − 2F_(d,3/4)(k)|.
```
To see w_d ≤ 7/129, first optimally couple the rates t and u, then use common uniforms for all d Bernoulli comparisons. Conditional on those rates the strings are nested, giving mean normalized disagreement |t−u|. The transport distance between the rate laws is the integral of the absolute signed CDF: its values times 43 on the successive nontrivial intervals are 2,1,−2,−4. The integral is (2·1/2+1·1/6+2·1/12+4·1/4)/43=7/129. Conversely each empirical frequency N/d can be coupled to its rate with mean absolute error at most 1/(2√d) by the binomial variance. The triangle inequality gives the limit of w_d.

For the glued law, extend the count-optimal coupling to the whole cones by sampling each local prescription conditionally on its shared bit string. Where a shared edge is disputed, delete its retained copy; otherwise keep their common choice. This never introduces a triangle, and Euclid's induced overlap has no edges between exclusive vertex sets, hence no additional mixed triangle. All nonshared edge marginals stay 28/43. The shared joint coupling is invariant under permuting its d positions. Both original missing probabilities are 15/43, so each shared edge retains probability exactly 28/43−w_d/2 after deletions. This proves the uniform floor 161/258. It is an explicit coupling using canonical proposals, not a proof that this is the best possible law after changing those proposals.

## Receipt and archive contrasts

The checker uses integer binomial weights through d=64; it includes the two-edge check as a regression. The remaining failure mode is important: arbitrary global selectors need not induce the canonical marginal on these *marked* overlapping cones, since a Ramsey limit can lose the marked edge positions. This proof by itself gives no strict upper bound below 28/43 for the full graph. For a separate marked-limit argument for a strict global gap, see [Erdős's nested-cone result](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md). Neither is a #592 dichotomy.

* [The tournament information-geometry audit](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/07-reflections/information-geometry-of-tournaments.md) is a warning not to exchange statistical distances without proof. Here total variation answers exact agreement, while normalized Hamming transport answers repair cost.
* [Schur packet transport](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/05-knowledge/results/lagrange_schur_doublet_packet_location_exact_transport_20261211.md) suggested quantile-coupling the one-dimensional compressed read, rather than aligning all bits one at a time.
* [The seven-line norm syndrome](https://github.com/eliottcassidy2000/math/blob/c5455700808c62542705060917b13d2aadb3157a/05-knowledge/results/session112_counting_interfaces_20261030/norms/NORM_DEFECT.md) derives a full interface defect from a small exact signed record. Here the sufficient signed record has five nonzero rate atoms.

```js
const K=[0,3,4,6,8,9,12], dd=[2,0,0,-1,-3,-2,4];
const a=Array(13).fill(0),b=Array(13).fill(0);
for(const [k,w] of [[3,27],[4,16]])for(let z=1;z<=k;z++){
 a[12*z/k]+=144*w*(k-z+1)/(k*k); a[0]+=144*w*(z-1)/(k*k);
 b[12*(z-1)/k]+=144*w/k;
}
if(K.some((x,i)=>a[x]-b[x]!==144*dd[i]))throw Error("rate table");
let s=0,A=0;
for(let i=0;i+1<K.length;i++){s+=dd[i];A+=Math.abs(s)*(K[i+1]-K[i]);}
if(A!==28)throw Error("integral");
const choose=(n,k)=>{let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;};
let powers=0;
for(let d=2;d<=64;d++){
 let pos=0n, h=0n, c=0n;const D=12n**BigInt(d);
 for(let j=0;j<=d;j++){
  const z=choose(d,j)*K.reduce((u,x,i)=>u+BigInt(dd[i])*BigInt(x)**BigInt(j)*BigInt(12-x)**BigInt(d-j),0n);
  if((j===0||j===d)?z<=0n:z>=0n)throw Error("sign");
  if(z>0n)pos+=z;
  c+=z;h+=c>=0n?c:-c;
 }
 const f=6n*D-2n*6n**BigInt(d)-3n*(4n**BigInt(d)+8n**BigInt(d))-2n*(3n**BigInt(d)+9n**BigInt(d));
 if(c||f!==pos||129n*h>7n*43n*D*BigInt(d))throw Error("transport");
 if(d===2&&516n*pos!==31n*43n*D)throw Error("two-bit");
 powers++;
}
console.log({powers,TVlimit:"6/43",meanCostLimit:"7/129",retentionFloor:"161/258"});
```
