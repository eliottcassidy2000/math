# A repeated cyclotomic root makes the forbidden gap decay like 1/m

The [fixed-gap criterion](https://github.com/eliottcassidy2000/math/commit/d617b48baa993f8b45193dbe522bb772754d4013) and [effective convergence theorem without circle zeros](https://github.com/eliottcassidy2000/math/commit/db428f3a5bcb210b60e6d7d7c590223b9726c355) distinguish exact divisibility from positive limiting excess. The binary motif
```
B=1+z+z³+z⁴=(1+z)(1+z³)=Φ₂² Φ₆
```
has exact counting density m/4 precisely for even m, but its odd-level excess is **Θ(1/m)**. Thus the exact gap never vanishes at a forbidden odd multiplicity and is not bounded away from zero there.

All convolutions below use forward shifts, equivalent to reversing the cyclic readout. Set u_i=x_i+x_(i+1). The cover condition is u_i+u_(i+3)≥m.

**Upper bound by two even seams.** Write m=4q+r with r∈{1,3}, and choose a period N=4L with N+12≤q and N=q+O(1). On its first half let u alternate between (r−1)/2 and (r+1)/2, and on its second half use the opposite parity. Away from the two seams u_i+u_(i+3)=r. At most six sites are deficient, each by one. Add one to the left u coordinate at each such site. The original u has alternating sum zero; the additions change it by at most six. Add at most six more units to a coordinate of the opposite parity to restore alternating sum zero. All constraints remain valid. The even cycle equations a_i+a_(i+1)=u_i now have an integer periodic solution: start from zero and use alternating partial sums. Its absolute values are at most N+12 by the alternating baseline and the repair budget. Set x_i=q+a_i≥0. The total slack is at most 24 on the whole period, so the excess density is at most 6/N=O(1/m).

**Lower bound from drift on every quiet interval.** On a run of zero-slack sites, u_(i+3)=m−u_i. The u values therefore repeat every six steps wherever both relations lie in the run. Their alternating six-term sum is 2(u_i−u_(i+1)+u_(i+2))−m, an odd nonzero integer. Consequently x drifts by this fixed nonzero step (up to sign) every six positions within the run. At a zero-slack site, all x are nonnegative and x_i≤m. Thus a run of length ℓ has floor((ℓ−1)/6)≤m, in particular ℓ≤6m+6. A cyclic periodic cover must pay at least one integer slack unit per 6m+7 positions. The excess density is therefore at least 1/[4(6m+7)].

Even multiplicities attain equality by alternating 0 and m/2 (or by the cyclotomic formula). The two seams at odd m control the average slack while the repeated root permits a long linear excursion in the raw integer readout. This provides a concrete obstruction to eventual constant excess without the simple-root hypothesis. It is a binary multicover statement, not a statement about prime contacts.

## Replay (Node.js)

```js
for(let L=2;L<=80;L++){
const N=4*L,H=N/2;for(const r of [1,3]){
 const u=Array.from({length:N},(_,i)=>Number(i>=H)^i%2).map(x=>x+(r-1)/2);
 const bad=[];for(let i=0;i<N;i++)if(u[i]+u[(i+3)%N]<r)bad.push(i);
 for(const i of bad)u[i]++;
 const alt=u.reduce((s,a,i)=>s+(i%2?-a:a),0);
 u[alt>0?1:0]+=Math.abs(alt);
 let y=0;const a=u.map(x=>y=x-y);
 if(y!==0)throw Error('period');const q=N+12,m=4*q+r;
 const x=a.map(v=>v+q), b=x.map((v,i)=>v+x[(i+1)%N]+x[(i+3)%N]+x[(i+4)%N]);
 if(Math.min(...x)<0||Math.min(...b)<m||b.reduce((s,t)=>s+t-m,0)>24)throw Error([L,r]);
 }}console.log("158 constructions checked");
```
