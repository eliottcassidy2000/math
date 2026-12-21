# Exact consecutive-read distances for the 5/7/11 plateau pool, at every length

This extends [Lagrange's linear readout](https://github.com/eliottcassidy2000/math/blob/5ecd7b20085dd335a0809c4065beebd10935ff9a/research/lagrange-triangular-plateau-xor-bank-exact-readout.md) and [Littlewood's short fault windows](https://github.com/eliottcassidy2000/math/blob/8c6244021ada3bb7ed2435fbe899faf4caa3a387/research/littlewood-plateau-pulse-bank-sharp-short-fault-windows.md). Take the even-index plateau samples in their established regime. A slot of length (p) is a (p)-periodic binary word with adjacent ones at an unknown cyclic phase. XOR the slots for (p=5,7,11). Treat active slots as unknown phases; in the optional model the zero tape is also allowed independently for each slot.

For consecutive reads of length (n=11q+r\), (0\le r<11), the minimum Hamming distance between distinct underlying allowed inputs, **for all (n\ge23)**, is

$
\begin{array}{ll}
2q+\mathbf 1_{r\ge9} &\text{all active},\\
2q+\mathbf 1_{r\ge10} &\text{optional}.
\end{array}
$

The exact budgets for minimum distance (1,2,3,4,5) are:
| Minimum distance needed | All active | Optional |
|---:|---:|---:|
| 1 | 13 | 14 |
| 2 | 16 | 17 |
| 3 | 20 | 21 |
| 4 | 23 | 23 |
| 5 | 31 | 32 |

Consequently (e) wrong bits and (s) indicated erasures need distance (2e+s+1), with no reread. Two wrong bits take **31/32** reads. For every (e\ge2) and no erasures, the exact budgets are **11e+9** and **11e+10**. One wrong plus one indicated erasure costs **23** in either model. The decoding rule can simply compare all legal inputs on the unerased coordinates. Necessity of the distance condition follows by erasing up to (s) differing coordinates and splitting the remaining differences between the two error sets.

## Why the finite replay proves arbitrarily long read bounds

Subtract a pair of inputs slot by slot. Each component has binary weight 0, 2, or 4. By CRT the full-period weight for the difference is

$
 (385/2)\left(1-\prod_{p\in\{5,7,11\}}(1-2w_p/p)\right).
$

The least nonzero weight is 70, attained exactly when only the (11)-slot changes and it changes in two positions. To check this, a nontrivial nonnegative factor is at most (9/11); a sole negative factor cannot attain the maximum product; two negatives arise only at 5 and 7 with weight four and give product at most (3/35). In the all-active case weight two in the (11)-slot comes from two adjacent phase starts: their two surviving positions are separated cyclically by 2 and 9. In the optional case a missing slot versus an active slot allows the more concentrated pattern of gaps 1 and 10. Rotating these pairs proves the claimed upper distance for every prefix length.

Let (b(n)) be the upper distance from the formulas, and write (n=385k+r) here, with (0\le r<385). Every difference with period weight (W) and its own prefix weight (w(r)) has weight (kW+w(r)), while (b(n)=70k+b(r)). The replay checks exactly two finite things: all length-(r) minima through one period (the last exception is (r=22)), and, for each difference word and residue length, that its possible initial deficit (b(r)-w(r)) is at most (W-70). That one-period credit means a word with a higher period weight cannot undercut the upper bound once a whole period is observed. A phase shift of the observation window is already included in the bank of all phases. This proves the formulas for all (n), not an extrapolation from window 385.

The [exact-versus-noisy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) supplies the observation distinction: this prices errors on sampled **binary plateau outputs**, not numerical errors in group orders or absolute difference heights. Nor does the argument compute those plateaus from a word problem or advance the finite-table halting problem.

## Replay (JavaScript)

```js
function run(optional) {
const p=[5,7,11], per=385,B=Array.from({length:3},(_,j)=>{
 const max=p[j];const w=[];
 for(let a=optional?-1:0;a<max;a++)for(let b=a;b<max;b++){
  const s=Array.from({length:max},(_,x)=>(a>=0&&(x===a||x===(a+1)%max)?1:0)^(b>=0&&(x===b||x===(b+1)%max)?1:0));
  if(!w.some(t=>t.join("")===s.join("")))w.push(s);
 }return w;
});
const d=Array(2*per+1).fill(Infinity);let W=Infinity,nCodes=0,maxCredit=0;
const base=(n)=>{let q=Math.floor(n/11),r=n%11;return 2*q+(r>=(optional?10:9)?1:0);};
for(const a of B[0])for(const b of B[1])for(const c of B[2]){
 if(!a.some(Boolean)&&!b.some(Boolean)&&!c.some(Boolean))continue;
 let x=0;const e=[0];
 for(let i=0;i<per;i++){x+=a[i%5]^b[i%7]^c[i%11];e.push(x);d[i+1]=Math.min(d[i+1],x);}
 W=Math.min(W,x);nCodes++;
 for(let r=0;r<=per;r++){
  d[per+r]=Math.min(d[per+r],x+e[r]);
  if(e[r]<base(r)){
   if(x===70)throw Error("minimum-period word below benchmark");
   maxCredit=Math.max(maxCredit,Math.ceil((base(r)-e[r])/(x-70)));
  }
 }
}
d[0]=0;
const bad=Array.from({length:per},(_,i)=>i).filter(n=>d[n]!==base(n));
if(!d.slice(per).every((v,i)=>v===base(per+i)))throw Error("full-period mismatch");
return {W,nCodes,maxCredit,baseUntil:bad.at(-1)+1,exceptions:bad.map(n=>[n,d[n],base(n)]),reads:Array.from({length:9},(_,i)=>d.findIndex(x=>x>=i+1))};
}
const x=run(false),y=run(true);
if(String(x.reads)!=="13,16,20,23,31,33,42,44,53" ||
   String(y.reads)!=="14,17,21,23,32,33,43,44,54")throw Error("small-window minima");
for(const z of [x,y]){
 if(z.W!==70||z.maxCredit>1||z.baseUntil!==23)throw Error("long-window certificate");
}
console.log({allActive:x,optional:y});
```
