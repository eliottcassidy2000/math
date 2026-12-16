# Thirteen-wheel crown capacity is at most 196

This tightens the [166–197 crown bracket](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md) to **166–196**. The compiler is the full mixed-weight, two-directed-difference model on thirteen coordinates. No claim is made that 196 is attained or that this resolves a statement about the actual prime rows.

## Add the missing 11 slice

Use A and B for the low and high shadows and the same named-coordinate notation as in Euler's proof. The A slice 11 has at least 4a rank-three members on the eleven unnamed coordinates: a weight-w low row containing both names contributes
`(w−2) C(11,3)/C(11,w−3)`.
This is at least four for w=3,4,5,6. The sole exception can be the weight-two row consisting of the two names, which contributes zero. If it exists then every other original row omits both names (the two directed differences are at least two), so it is possible only for i=k=1,j=l=0,a=1. In that case use the safe bound 4(a−1), otherwise 4a. Call this bound A3. The 11 exclusion test becomes
`max(A1,A2,V3(A3)) + ceil(30b/7) ≤ 330`,
where V3 is the minimum upper-shadow size from rank three to rank four on eleven coordinates. All other bounds and the complement passage are unchanged.

## Price the same high row on every pair of names

For each named pair and admissible (a,b), use its slack in the four inequalities. Measure the slack in sevenths of a shadow, using the unrounded old B11 baseline 30b/7 in this accounting. If a high row of weight w has named pattern m, the exact weighted contribution to slice s is zero unless it contains s and deletes at most one named coordinate. For m=s it is
`(w−|s|) C(11,6−|s|)/C(11,w−1−|s|)`.
For m strictly containing s by one name replace w−|s| by 1. In either case subtract the corresponding old baseline: 7−|s| for exact 00/10/01, 1 when one extra name is deleted, 30/7 for exact 11. All extras are nonnegative. These are additive lower bounds on the B shadow, because the immediate shadows are antichains and the maximal-chain lift is linear before the upper-shadow test.

A row of weight w misses C(13−w,2) pairs of names, meets exactly one name in w(13−w) pairs, and meets both in C(w,2) pairs. Summing 00+10+01, or 00+10+01+11, is symmetric in the names, so the 10/01 orientations of the single-name pairs count **once in total**. The first three slices alone charge at least the following per unit of weight above seven, in sevenths of a shadow:
```
weight                 8       9       10       11
00+10+01 per unit      686     1365    2779     6802.25
additional 11         0       90      390      1320
```
Thus **each** choice of combined slices (first three, or all four) must supply at least 686(V−7y) across the named pairs. Maximize the combined slack for a pair over its jointly admissible (a,b), then sum those maxima. Maximizing independently over pairs only relaxes the required inequality. On the complement the required supply is 686(6x−U). Both slice choices are tested; a choice alone need not suffice.

## Replay

Use the cited 197-upper-bound code, replacing its final 198 frontier by the 197 frontier with the same final filters. Add V3=H(3) and include the new A3 inequality in ck, in both directions via choices. Collect the good profiles emitted by sweep as `raw`: there are 16,814 multisets reaching its leaves and 6,775 surviving its degree ledger. Append the integer replay below. It leaves no survivor. Taking subfamilies preserves the defining differences, so exclusion at 197 proves the ceiling of 196.

```js

const cache=new Map;function bill(x,y,R,m){let sum=0;for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 const [u,s]=R[i],[v,t]=R[j],k=[x,y,u,s,v,t,m].join();
 let M=cache.get(k);
 if(M===undefined){M=Math.max(...choices(x,y,R[i],R[j]).map(([a,b])=>{
   let A0=6*x-5*(u+v)+4*a,A1=5*u-4*a,A2=5*v-4*a,A3=4*(a-(u===1&&v===1&&s===0&&t===0&&a===1?1:0));
   let r=[7*(462-V5[A0]-(7*y-6*(s+t)+5*b)),7*(462-Math.max(A0,V4[A1])-(6*s-5*b)),7*(462-Math.max(A0,V4[A2])-(6*t-5*b)),7*(330-Math.max(A1,A2,V3[A3]))-30*b];
   return r.reduce((z,a,s)=>z+(m>>s&1?a:0),0);
  }));cache.set(k,M);}
 sum+=M;
}
return sum;
}

const keep=raw.filter(([x,y,U,V,R])=>[7,15].every(m=>
 bill(x,y,R,m)>=686*(V-7*y)&&bill(y,x,R.map(([a,b])=>[y-b,x-a]),m)>=686*(6*x-U)));
if(raw.length!==6775 || keep.length)throw Error('frontier '+keep.length);
console.log('6,775 checked marked profiles; no family of size 197');

```
