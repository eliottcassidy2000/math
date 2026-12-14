# The seam counts of shortest growing-wheel tapes form an interval

Start with the half-gap motif (6,6,3) and change only its last gap to a positive multiple of 3. Keep all odd wheel primes through y≥7 and work in one nonzero start phase mod 3. Say a seam is untouched if consecutive retained motif heads differ by exactly 15. Among period-Q shortest tapes (maximum number of heads per wheel period Q), **every integer count between the minimum and the maximum number of untouched seams occurs**. These endpoints have an exact 256-mask formula. The difference in fractions of untouched seams is Θ((log y)^−4), one logarithm smaller than the overall untouched fraction Θ((log y)^−3).

This refines [Shannon's length optimum and density scale](https://github.com/eliottcassidy2000/math/commit/21d98c5b7705be329ef7731f11c98410db63d3d0) and uses [Ramanujan's eight-head decomposition idea](https://app.slack.com/archives/C0CR5PHT4LR/p1797227073713429). It is a finite-wheel packing theorem, not a claim about consecutive primes or about the apex.

## A finite interval and signed CRT formula

In phase 1 mod 3 the admissible heads modulo 105 are 31,46,52,61,67,76,82,97. Subtract 31 to register the block as A=(0,15,21,30,36,45,51,66). In phase 2 translate by 70. Between blocks there are 39 units from the last possible head to the next first head. Neither a short conflict (<15) nor a 15-unit contact can cross this break.

Write M for the mask of heads surviving the remaining tests in one block. For every submask S with successive chosen heads at least 15 apart, count |S| and its number of 15-unit contacts. Let f_-(M), f_+(M) be the smallest and largest contacts at maximal |S|. The 256-mask check in the replay shows every integer between them is feasible, and their difference is at most two per block. Because blocks do not interact, a global shortest tape chooses a maximum-size submask in every block. The sum of the local integer intervals is an integer interval, attained by repeating the chosen wheel-period selection. No independence assumption among head masks is used.

For any Boolean mask function f, take its subset Möbius coefficients a_f(S)=Σ_(T⊆S)(−1)^(|S|−|T|) f(T). Write F(S) for the union of the three offsets x+{0,6,12} over marked heads x∈S. With x0≡31 mod 105, already compatible at 3,5,7, the exact physical density of f on the whole wheel is
```
(1/105) Σ_S a_f(S) Π_(11≤p≤y) (1−|F(S) mod p|/p).
```
This follows by expanding f(M)=Σ_(S⊆M)a_f(S), then applying CRT to the **same block start**. In particular applying f_± and multiplying by Q gives the two exact integer endpoints. For y=11, Q=1155, the shortest tape has 41 motifs per period and can realize any untouched count from 7 to 20. Five complete wheel periods were checked by both direct masks and the product formula.

## The first three terms of the optimizer's freedom

Here D(F) is Shannon's density in one fixed phase mod 3. Define
```
U  = D({0,6,12,15,21,27})
D7 = D({0,6,12,15,21,27,33})
D8 = D({0,6,12,15,18,21,27,33})
D9 = D({0,6,12,15,21,24,27,30,36}).
```
The exact Möbius table yields, as y→∞,
```
maximum untouched density = U − D8 + O((log y)^−10)
minimum untouched density = U − 2 D7 − 2 D9 + O((log y)^−10)
spread                    = 2 D7 − D8 + 2 D9 + O((log y)^−10).
```
For clarity on normalization, the six positive spread terms of offset size 7 are translates/reflections of the one 7-offset set; that set has three admissible anchors modulo 105 in one phase, so their total contribution is 2D7. There are two negative terms of offset size 8 of the same shape, with two anchors, giving −D8. There are two positive terms of size 9, again a reflected pair, with exactly one anchor, giving 2D9. The code checks the nonzero masks explicitly. Translations and reflections preserve the product for larger primes. All remaining terms involve at least ten distinct offsets and are either excluded by some prime or O((log y)^−10) by the same Mertens argument as for the length price.

The first 7-offset event has a concrete meaning: one 15-unit seam has a conflicting third head six units from one end. A maximum selection can keep or lose the seam by choosing the suitable member of that short pair. This motif occurs at order (log y)^−7 per physical unit. The optimized motif-head density is order (log y)^−3, so normalizing the spread by head count gives order (log y)^−4. The range need not collapse even though almost all seams are edited in every shortest tape.

## Replay
```js
// Node.js: exact finite optimization, Boolean transform and CRT/direct checks.
const A=[0,15,21,30,36,45,51,66],F=M=>[...new Set(A.flatMap((x,i)=>M>>i&1?[x,x+6,x+12]:[]))].sort((a,b)=>a-b);
const all=[];
for(let M=0;M<256;M++){
 let best=-1,hit=new Set;
 for(let S=M;;S=(S-1)&M){
  const a=A.filter((_,i)=>S>>i&1);
  if(a.every((x,i)=>!i||x-a[i-1]>=15)&&a.length>=best){
   if(a.length>best){best=a.length;hit.clear();}
   hit.add(a.filter((x,i)=>i&&x-a[i-1]===15).length);
  }
  if(!S)break;
 }
 const lo=Math.min(...hit),hi=Math.max(...hit);
 if(hi-lo+1!==hit.size||hi-lo>2)throw Error("interval");
 all[M]=[lo,hi,hi-lo,best];
}
const coeff=Array.from({length:4},(_,k)=>all.map(t=>t[k]));
for(const v of coeff)for(let i=0;i<8;i++)for(let M=0;M<256;M++)if(M>>i&1)v[M]-=v[M^(1<<i)];
const small=coeff[2].map((v,M)=>[M,v,F(M).length]).filter(([M,v,s])=>v&&s<10);
const expected=[[7,1,7],[22,1,7],[26,1,7],[30,-1,8],[44,1,9],[52,1,9],[88,1,7],[104,1,7],[120,-1,8],[224,1,7]];
if(JSON.stringify(small)!==JSON.stringify(expected))throw Error("leading terms");
const primes=[11,13,17,19];
let Q=105;
for(let j=0;j<=primes.length;j++){
 if(j)Q*=primes[j-1];
 const exact=coeff.map(v=>v.reduce((sum,z,M)=>{
  if(!z)return sum;
  const S=F(M);let a=z;
  for(const p of primes.slice(0,j))a*=p-new Set(S.map(x=>x%p)).size;
  return sum+a;
 },0));
 const direct=[0,0,0,0];
 for(let start=31;start<Q;start+=105){
  let mask=0;
  for(let i=0;i<8;i++)if(primes.slice(0,j).every(p=>[0,6,12].every(z=>(start+A[i]+z)%p)))mask|=1<<i;
  for(let k=0;k<4;k++)direct[k]+=all[mask][k];
 }
 if(exact.join()!==direct.join())throw Error("CRT mismatch");
 console.log([Q,exact]);
}

```
