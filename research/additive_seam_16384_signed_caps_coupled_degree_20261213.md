# The 16,384-row seam: 16,768,582–16,769,024

The unrestricted binary additive seam at 16,384 rows has lower bound **16,768,582**, improving by 1,004 over the signed-cap-only bound. The rank-three pullback gives **16,769,024**. The gap is 442, not an attainment claim.

Combine [Shannon's signed polar caps and the 8,192 exact optimum](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) with the [coupled transverse-budget argument](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md). The small certificate below can be appended to Shannon's model function.

Assume total M≤B=16,768,580. An optimal half would force the actual upper endpoint by the matched-join bound, so every half costs at least H=4,190,456. The direction ceiling gives m_d≤B−4H=6756. The signed clique recurrence excludes every direction count from 775 through 5753. A high direction exists by averaging the half restrictions (otherwise all directions contribute at most 774). The same Walsh code triangle inequality gives m_(d+e)≥2·5754−6756=4752 for two distinct high directions. It cannot be low, so the high directions together with zero form a subspace U. The sums M≥4H+5754, M≥5754(|U|−1) and M≤6756(|U|−1)+774(q−|U|) leave only |U|=1024 or 2048.

With u=|U|, b=u−1, z the mean of its nonzero direction counts, set p(m)=m(q−2m)(1−u/q)/2. Let L be the chord of p over [5754,6756]. Using the established cancellation inequality, X−S_N(X)/b≥L(z), where X=M−bz, N=q(q/u−1), and S_N balances 2X among N degree slots. The left side increases on the relevant X range, so replace X by the upper bound B−bz. In the variable Y=B−bz the difference Y−S_N(Y)/b−L((B−Y)/b) is decreasing, since L'<−b. Thus its maximum is obtained at z=6756. After scaling by 4b it is −5,747,996 for u=1024 and −46,033,129,240 for u=2048. Both contradict feasibility. The total is even, giving the stated floor. This calculation does not settle the remaining 442 errors.

```js
const q=16384,H=4190456,B=16768580,l=5754,s=774,h=B-4*H;
const f=model(14).f;
for(let m=s+1;m<l;m++) if (f(m)<=B) throw Error("direction band "+m);
const sizes=[];
for(let u=2;u<=q;u*=2) if ((q-u)*s+(u-1)*h>=4*H+l && (u-1)*l<=B) sizes.push(u);
if (sizes.join()!=="1024,2048") throw Error("subspace sizes");
for (const u of sizes) {
  const b=u-1,N=q*(q/u-1),x0=B-b*h,x1=B-b*l;
  const k=Math.floor(2*x0/N),k1=Math.floor(2*x1/N);
  const S=k*(2*x0-N*(k+1)/2),p4=m=>2*m*(q-2*m)*(q-u)/q;
  const margin=4*b*x0-4*S-b*p4(h),slope=p4(h)-p4(l)+4*b*(h-l);
  if(2*k1>=b || slope>=0 || margin>=0) throw Error([u,margin,slope]);
  console.log({u,margin,slope});
}
```
