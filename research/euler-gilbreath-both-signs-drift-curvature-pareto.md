# Complete common-phase drift–curvature frontiers

[Shannon's endpoint results](https://github.com/eliottcassidy2000/math/blob/3efb691801d5f2b76a29320ca2b0f87a157e75dd/research/shannon-gilbreath-both-orientations-common-phase-minimum-scale.md) separately minimize drift and odd curvature for all seams of both signs. Here are all undominated pairs (s,c) from width 9 to 17. Global dilation additionally requires c dividing s.

- Width 9 (forced odd primorial 105): free (105,27), (945,21), (1155,15), (1680,3); global (945,21), (1155,15), (1680,3).
- Width 11 (forced odd primorial 1155): free (1155,15), (20790,3); global (1155,15), (20790,3).
- Width 13 (forced odd primorial 15015): free (15015,81), (75075,57), (90090,3); global (15015,195), (90090,3).
- Width 15 (forced odd primorial 15015): free (15015,123), (495495,51), (570570,33), (1021020,15), (2012010,9), (6456450,3); global (285285,8151), (510510,2145), (525525,429), (570570,33), (1021020,15), (6456450,3).
- Width 17 (forced odd primorial 255255): free (255255,1929), (765765,825), (1021020,399), (1276275,171), (2042040,15), (35480445,3); global (2042040,15), (35480445,3).

In particular at width 15, (2012010,9) beats a jump directly from curvature 15 to 3 if only the curvature is scaled, but it is unavailable under global dilation. Width 11 has no intermediate tradeoff at all. At width 17 global dilation must jump straight to drift 2042040, eight times the minimum unrestricted drift, but already achieves curvature 15.

## Proof and finite replay

For odd width n, the union of offsets in half-gap units is s[0,n−2] and ±c+s[1,n−1]. Use the proven necessary odd primorial dividing s and 3 dividing odd c. Checking prime residues of the union is exact. Its size is at most 3(n−1), so no larger prime matters. For each increasing s, test only c below the best previous curvature: the first passing c is a new record; all other points with this s are dominated. Terminate at c=3, the provable absolute minimum. This does not require a bound on c besides c<s and the record cutoff. The primality problem is not solved; all entries are exact local common-starting-phase optima.

```js
for(const n of [9,11,13,15,17]){
 const P=[];
 for(let p=3;p<=3*(n-1);p+=2){
  let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break}
  if(prime)P.push(p);
 }
 const M=P.filter(p=>p<=n).reduce((a,b)=>a*b,1);
 const A=P.map(p=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,c)=>{
  const z=new Set();
  for(let i=0;i<n;i++){
   if(i<n-1)z.add(s*i%p);
   if(i>0){z.add((s*i+c)%p);z.add((s*i-c+p)%p);}
  }
  return z.size<p;
 })));
 for(const global of [false,true]){
  let best=Infinity, frontier=[];
  for(let s=M;best!==3;s+=M)for(let c=3;c<Math.min(best,s);c+=6){
   if(global&&s%c!==0)continue;
   if(P.every((p,i)=>A[i][s%p][c%p])){frontier.push([s,c]);best=c;break;}
  }
  console.log(n,global,frontier);
 }
}
```
