# A companion, not the biggest mark, controls the second cap-breaking cone

[Fermat's frontier](https://github.com/eliottcassidy2000/math/blob/c2469e9a70b25afb95d94de63ce0f9b876867a61/research/gilbreath-first-eight-million-frontier-overlapping-cones.md) identified the first two depth-161 cap breaks. [Hardy's shared-gap trace](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md) follows both backward to the real gap 180 between 93,685,439 and 93,685,619, and finds that lowering just that gap synthetically to 178 increases the second apex from 8 to 12. The missing numerical read can be isolated **eight folds before** the final face.

At depth 153, the second cone (apex ending at prime rank 5,418,143, counting 2 as rank one) has nine inputs, in increasing right-end rank:
```
(w,0,4,0,h,2,0,2,0).
```
The actual pair (w,h)=(12,24) becomes (16,22) after the synthetic raw-gap edit. In both cases the surrounding seven values are unchanged.

## Exact two-mark law

On the whole real region w≥12 and h≥w+4, write v=w−12≥0 and u=h−w−4≥0. Just before the last fold the outgoing arms are precisely
```
(u, u+v+8) = (h−w−4, h−8).
```
For a check without case guesses, substitute h=u+v+16 and w=v+12 at the seed. At every subsequent gate the difference of the two parent affine forms has all coefficients (including constant) of the same weak sign, so taking its absolute value just fixes that sign on the whole quadrant. The replay performs this symbolic three-coefficient fold. The final result is **w−4**, independent of h throughout the region. Hence the edited apex rises by four because the earlier companion w rises by four, even though the large common mark h falls by two. Knowing h exactly and knowing w only by parity is not enough: at h=24 both companions 12 and 16 satisfy the inequalities.

This also gives the exact link to [Riemann's divided depth-155 window](https://github.com/eliottcassidy2000/math/blob/4b23c38687b07ed4cbbc938228d3ccd7b4544b31/research/gilbreath_sparse_cap_six_materialization_and_first_breaking_cones.md). In undivided heights its seven entries are (w−4,0,h−4,2,h−4,0,0). Under the raw-gap edit, the two equal inner heights change 20→18 and still cancel; the first height changes 8→12. Thus the reversal is explained by a magnitude that was fixed in the two-inner-height calculation.

The decoupling is specific to these surrounding values and inequalities. For comparison, hold all actual depth-153 neighbors fixed and vary only h, including in the first cone. Both overlapping cones then fold to the five outputs
```
(|h−18|, 2, 2, 0, 8),   h≥16.
```
Thus a context-aware late certificate can read the early companion and a dominance bound rather than the hot mark itself. No claim is made that a raw gap perturbation leaves the other depth-153 inputs fixed in general, or that the perturbed gaps are consecutive primes. The result isolates a local failure of monotone clipping, not a global cap or wall bound.

```js
const N=5418300,L=95000000,M=new Uint8Array((L+1)>>1),P=new Uint32Array(N);let n=1;P[0]=2;for(let q=3;n<N&&q<=L;q+=2){if(M[q>>1])continue;P[n++]=q;if(q*q<=L)for(let w=q*q;w<=L;w+=q+q)M[w>>1]=1;}if(n!==N)throw Error(n);
const A=5418139,B=5418143, first=A-200,last=B+60, raw=Array.from(P.subarray(first-1,last));
const R=[raw];while(R.at(-1).length>1){let a=R.at(-1);R.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])));}
function fold(a,t){for(let i=0;i<t;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a}
const hot=5417987, hotGiven=[P[hot-2],P[hot-1]];
if(String(hotGiven)!=="93685439,93685619")throw Error(hotGiven);
const b=R[1].slice(B-161-first,B-first);
for(let g of [178,180]){
 let a=b.slice();a[hot-(B-161)-1]=g;
 let nine=fold(a,152), height=fold(nine,8)[0];
 const expected=g===178?[16,0,4,0,22,2,0,2,0]:[12,0,4,0,24,2,0,2,0];
 if(String(nine)!==String(expected)||height!==nine[0]-4)throw Error({g,nine,height});
 console.log({g,nine,height});
}
let a=[[0,1,12],[0,0,0],[0,0,4],[0,0,0],[1,1,16],[0,0,2],[0,0,0],[0,0,2],[0,0,0]];
for(let k=0;k<8;k++)a=a.slice(1).map((b,j)=>{
 const c=b.map((x,i)=>x-a[j][i]);
 if(c.every(x=>x>=0))return c;
 if(c.every(x=>x<=0))return c.map(x=>-x);
 throw Error(c);
});
if(String(a[0])!=="0,1,8")throw Error(a);
console.log({coefficients:a[0]});
```
