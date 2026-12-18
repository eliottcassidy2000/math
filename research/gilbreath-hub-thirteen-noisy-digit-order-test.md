# Sharp digit-error budgets for the thirteen-return order test

Start with the [fixed-multiset long-order census](https://github.com/eliottcassidy2000/math/blob/92cafb162907627d50916e281ce793ded43bae11/research/gilbreath-hub-thirteen-order-rigidity-from-short-window.md) and [Euler's clean digit test](https://github.com/eliottcassidy2000/math/blob/fc38a55d74b298f8e3f8b72ec0047053f43c5d1c/research/gilbreath-hub-thirteen-six-minimal-banks-and-one-word-read.md). Retain exact short-prime tests 307 and 359, leaving one marked target and 270 rival orders. Physical reads are named choice-block digits among the 65 positions. A read set must distinguish the target from *all* rivals; it need not tell two rival orders apart. For any combination of e adversarial wrong reports and h named erasures the exact criterion is distance at least t=2e+h+1 on the read positions.

| Required distance t | Minimum physical reads | Number of minimum banks |
|---:|---:|---:|
| 1 | 2 | 35 |
| 2 | 4 | 245 |
| 3 | 6 | 463 |
| 4 | 8 | 210 |

Distance 5 is impossible even reading all 65 digits. In particular, one wrong digit costs six fixed reads, not three; two wrong digits cannot be corrected without another exact constraint.

Both lower and upper bounds have short structural certificates. The following rivals differ from the target on disjoint sets, and each remains valid after the two exact prime tests:
```
72,6,29,86,48,103,15,75,72,87,84,32,0 : 17,20,42,45
15,6,103,0,48,84,29,75,86,87,72,32,72 : 1,2,4,11,13,14,15,16,27,28,30,32,35,52,61
```
The short four-position support disallows distance five. The disjointness forces at least 2t distinct reads. **Reading 11,17,13,20,14,42,15,45 in that order** attains the bound at each even stopping point: every rival differs on at least t of the first 2t digits.

A hybrid further separates exact and noisy reports. Without using 419, exactly three additional short primes (257,293,337) reduce the one-error digit price to three; each admits the same optimal three-digit bank {11,13,14}. Other additional primes leave a higher three-distance cost. Prime 419, if allowed as an extra exact test, selects the target without any digit read as already known. All claims concern this named multiset and wheel model.

## Replay
As in the linked long-order census, use its 15,335 orders and the published coherent phase boxes. Let `Z` be the 270 long orders other than the target passing 307 and 359 on the ten-return window at start 2. For each rival encode its differing physical positions in a 65-bit mask (least significant bit is position 1). For a further prime p keep only rivals that pass p on the same window. For a fixed t, remove mismatch masks containing another mask, then branch on every choice meeting the remaining deficit of a cheapest unsatisfied mask. Such a branch is exhaustive because every completion must contain a subset of that size from the mask. Equal selected sets are memoized.

```js
function bank(Z,t){
 const pc=x=>x.toString(2).split("1").length-1;
 const D=[...new Set(Z)].sort((a,b)=>pc(a)-pc(b)).filter((a,i,S)=>!S.slice(0,i).some(b=>(a&b)===b));
 const bits=x=>{const o=[];while(x){const b=x&-x;x^=b;o.push(b);}return o;};
 let best=66,solutions=new Set(),seen=new Set();
 function dfs(x,k){
  if(k>best||seen.has(x))return;seen.add(x);
  let c=Infinity,R=[],r=0;
  for(const d of D){
   const need=t-pc(d&x);if(need<=0)continue;if(need+k>best)return;
   const H=bits(d&~x);let cost=1;for(let j=1;j<=need;j++)cost=cost*(H.length+1-j)/j;
   if(cost<c){c=cost;R=H;r=need;}
  }
  if(!r){if(k<best){best=k;solutions.clear();}solutions.add(x);return;}
  function choose(i,j,y){if(!j){dfs(y,k+r);return;}for(let d=i;d<=R.length-j;d++)choose(d+1,j-1,y|R[d]);}
  choose(0,r,x);
 }
 dfs(0n,0);return {D:D.length,best,solutions:[...solutions]};
}
const radix=[3,3,2,2,3], digits=w=>w.flatMap(x=>radix.map((d,j)=>Math.floor(x/radix.slice(j+1).reduce((a,b)=>a*b,1))%d));
const makeMask=(w,target)=>digits(w).reduce((m,d,j)=>d===digits(target)[j]?m:m|(1n<<BigInt(j)),0n);
const cert=[11,17,13,20,14,42,15,45], pc=x=>x.toString(2).split('1').length-1;
const target=[72,6,29,72,48,103,15,75,86,87,84,32,0], M=Z.map(w=>makeMask(w,target));
for(let t=1;t<=4;t++){
 const got=bank(M,t);
 if(got.best!==2*t||got.solutions.length!==[35,245,463,210][t-1])throw Error('minimum');
 const x=cert.slice(0,2*t).reduce((s,j)=>s|(1n<<BigInt(j-1)),0n);
 if(M.some(m=>pc(m&x)<t))throw Error('nested certificate');
}
```

This is a Hamming target-versus-rest certificate, not a bound for recovering every order and not a real-prime claim.
