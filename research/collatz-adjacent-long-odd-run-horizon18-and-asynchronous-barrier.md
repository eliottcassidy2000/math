# Eighteen-step adjacent join bank, and why asynchronous suffix clocks cannot add whole classes

Continue [the long odd-run adjacent family](https://github.com/eliottcassidy2000/math/blob/cfc0aab2873af13ef2d2ec0043663fc9929f78b3/research/littlewood-collatz-adjacent-merge-after-long-odd-run-two-clock-cutoffs.md). Start at 2^m u−2 and 2^m u−1, u odd positive. After m shortcut steps the two rays are X−1 and 3X−1, X=3^(m−1)u. A smaller-source join certifies the upper seed by induction if the upper ray has not yet dropped.

**At m≥20, exactly 72,418 of the 131,072 odd address classes mod 2^18 give a common suffix landing within 18 subsequent shortcuts on each ray.** In every one of those classes the upper ray is still above its seed. This is about 55.25%, compared with 65/128 at horizon 8. It is exact for this adjacent neighbor and a landing in both post-run suffixes, not a bound when other starting seeds or earlier landings are allowed.

## Why unequal suffix times cannot add a class

Fix any two suffix words of lengths i,j≤H. The slopes in X are 3^a/2^i and 3^(b+1)/2^j. Equality of slopes forces i=j by the valuation at 2. Thus an asynchronous equality can occur only at an isolated X in its parity cylinder. More generally, for any unequal slopes the respective numerators are 3^a X+C−3^a and 3^(b+1)X+D−3^b. At a length i, the shortcut carry obeys 0≤C≤3^i−2^i (the all-odd maximum), so |C−3^a|≤3^i, with the analogous bound at j. Clearing the common denominator 2^H bounds any positive isolated X by 2·3^H, since the coefficient of X is a nonzero integer. But X≥3^(m−1)>2·3^H for m≥H+2. This proves the collapse from two suffix clocks to one for **every** such long initial run, without a finite search for exceptional roots.

## Exact coverage and the before-drop guard

The row of first equal-time joins at lengths 2,8,9,…,18, measured on the common modulus 2^18, is
`65536, 1024, 1024, 768, 768, 640, 544, 496, 448, 420, 388, 362`.
The other lengths have none. To test whole-cylinder equality, use the two representatives X=a and X=a+2^18. Their suffix words through 18 steps are identical on each ray, so this checks the affine identity exactly. At each step i up to a certified merge, if the upper ray has used o odds after the initial m, its linear multiplier on the original upper seed is 3^(m+o)/2^(m+i), with nonnegative carry. Every counted class passes the strict multiplier check at m=20, hence at larger m as well. At m=19 four residue classes fail that slope check at some step, so 20 is sharp for the uniform positive-slope guard over the full bank.

For comparison the largest isolated root of any pair of suffix times in the horizon-18 scan is X=43691; the largest isolated root outside the already covered equal-time classes is X=1441. Neither can occur under the long-run condition.

```js
const H=18,M=1<<H,C=Array(H+1).fill(0);
const P3=Array.from({length:42},(_,i)=>3n**BigInt(i));
const P2=Array.from({length:42},(_,i)=>2n**BigInt(i));
const F=x=>x%2?(3*x+1)/2:x/2;
let max=0,maxOnly=0,bad19=0,bad20=0;
for(let a=1;a<M;a+=2){
 const u=[a-1],v=[3*a-1],U=[a+M-1],V=[3*(a+M)-1],o=[0];
 for(let i=1;i<=H;i++){
  o.push(o.at(-1)+v.at(-1)%2);
  u.push(F(u.at(-1)));U.push(F(U.at(-1)));
  v.push(F(v.at(-1)));V.push(F(V.at(-1)));
 }
 const t=u.findIndex((x,i)=>x===v[i]&&U[i]===V[i]);
 if(t>=1){
  C[t]++;
  for(let i=1;i<=t;i++)if(P3[20+o[i]]<=P2[20+i]){bad20++;break;}
  for(let i=1;i<=t;i++)if(P3[19+o[i]]<=P2[19+i]){bad19++;break;}
 }
 for(let i=0;i<=H;i++)for(let j=0;j<=H;j++){
  const q=u[i]-v[j],d=U[i]-V[j]-q;
  if(!d||(-q)%d||(-q)/d<0)continue;
  const x=a-M*q/d;max=Math.max(max,x);
  if(t<0)maxOnly=Math.max(maxOnly,x);
 }
}
if(C.join()!=="0,0,65536,0,0,0,0,0,1024,1024,768,768,640,544,496,448,420,388,362"
 ||max!==43691||maxOnly!==1441||bad19!==4||bad20!==0)throw Error();
```
