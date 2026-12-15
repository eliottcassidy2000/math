# Sliding the real 248-gap collar: two shared interval sums and exact local cooling

Anchor rank k at the prime 191,913,031, whose predecessor is 191,912,783. At absolute-difference depth 172 retain right-ending ranks k+20 through k+120. This is the actual consecutive-prime row, verified by the local sieve in the replay. On that row allow independent flips 0↔4 only at offsets
```
44,46,48,50,51,52,53,54,58,60,61,64,65.
```
Everything else is exact. The flips are synthetic comparison inputs, not proposed changes to the prime sequence. This extends the [single shared child](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) to every surviving sliding cone of the finite panel. It complements, not replaces, the [arbitrary-continuation state](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md).

Write a,b,c for the flips at 44,48,50, and z=a+2b+4c. For each depth, the maximum is over all cones completely inside the 101-site panel. Exact maxima over each completion, in z order:

| Depth | Panel maxima |
|---|---|
| 188 | 12,8,8,4,8,4,8,4 |
| 189 | 10,6,4,2,6,2,6,2 |
| 190 | 8,4,4,2,4,2,4,2 |
| 191–192 | 8,4,2,2,4,2,4,2 |
| 193–198 | 6,2,2,2,2,2,2,2 |
| 199 through the rest of the panel | at most 4 for every completion |
| 205 through the rest of the panel | at most 2 for every completion |

Thus on the original completion this panel, as opposed to the whole 248-gap cluster, first reaches caps four and two at depths **199** and **205**. The nonincrease after reaching a cap follows from taking absolute differences of nonnegative values; the table needs no computation after depth 205. The [entire cluster guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md) contains other cones and still needs deeper plateaus.

## Exact interval-sum price, reused across slides

At every depth 190–198 there is a breach somewhere in this panel iff **a=b=c=0**. Measure the ordinary sum on offsets [48,50]; its actual value 14 occurs iff b=c=0, since the middle height is the fixed 6 and both other heights start at 4. Only in that case measure the height at 44, whose actual value 0 detects a=0. These are two fixed interval sums, or two adaptive sums in the worst case. The same observations certify the simultaneous verdict over all the sliding cones and depths specified; this does not assert that both individual cap verdicts in an arbitrary continuation only need those two sums.

One interval sum cannot even certify the actual failure. If it misses a marked site, flip that site alone. If it contains all three, flip a and b together: the +4 and −4 cancel. In each case the sum is unchanged and all these depth-190–198 panels become cap-four safe. Three arbitrary XORs are necessary and sufficient for the verdict (restrict to the three active bits and use the degree-three singleton). The integer sum saves one read by treating the two equal-direction flips as a joint threshold, not by masking their identities recoverably. This prices the local question only. It supplies neither the depth-172 global baseline nor any infinite prime gap or run bound.

## Replay (8,192 completions)

```js

const S=191904001,T=191916001,p=[];
for(let x=S;x<=T;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const k=p.indexOf(191913031);if(p[k-1]!==191912783)throw Error('gap');
function row(lo,hi,dep){let A=p.slice(k+lo-dep,k+hi+1);for(let j=0;j<dep;j++)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A;}
function apex(A){while(A.length>1)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A[0];}

function verify(){

const lo=20,hi=120,base=row(lo,hi,172),I=[44,46,48,50,51,52,53,54,58,60,61,64,65], B=[44,48,50];
const expected={17:[12,8,8,4,8,4,8,4],18:[10,6,4,2,6,2,6,2],19:[8,4,4,2,4,2,4,2],20:[8,4,2,2,4,2,4,2],21:[8,4,2,2,4,2,4,2]};
for(let w=22;w<=27;w++)expected[w]=[6,2,2,2,2,2,2,2];
const cap=(w,z)=>w>=28?4:expected[w][z];
function max(A){return A.reduce((m,x)=>Math.max(m,x),0);}
if(I.some(x=>![0,4].includes(base[x-lo])))throw Error('not toggle');
for(let m=0;m<1<<I.length;m++){
 let A=base.slice(),z=0;I.forEach((u,j)=>{if(m>>j&1){A[u-lo]=4-A[u-lo];let b=B.indexOf(u);if(b>=0)z|=1<<b;}});
 const pair=A[48-lo]+A[49-lo]+A[50-lo],single=A[44-lo];
 if((pair===14&&single===0)!==(z===0))throw Error([m,z,'count']);
 for(let w=1;w<=34;w++){const h=max(A);if(w>=17&&w<=27&&h!==cap(w,z))throw Error([m,z,w,h]);if(w>=28&&h>4)throw Error([m,w,h]);if(w===34&&h>2)throw Error([m,w,h]);A=A.slice(1).map((x,k)=>Math.abs(x-A[k]));}
}
return {completions:1<<I.length,expected,actualFirstCap4:199,actualFirstCap2:205};
}
console.log(verify());
```
