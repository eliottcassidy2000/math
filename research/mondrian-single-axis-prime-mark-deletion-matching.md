# Six adjacent Mondrian rounding deletions on one axis

On the eventual gap-one frontier of the fixed 24-tile frame, the [two-horizontal-prime cap](https://github.com/eliottcassidy2000/math/blob/a5bb1a61aa2c06bd21402b927e22715625905a54/research/littlewood-mondrian-double-mark-superadditive-rounding.md) is three when both primes exceed 24 and each is marked at valuation one. But with three such primes, the general bound of six is sharp **even without using the vertical axis**. There are exactly two unordered three-prime banks that do it: {59,137,229} and {37,97,809}. The full bound 2m is attained with every bank size m=3,…,8.

## Marked matching criterion

For m distinct primes >max(24,m), put P equal to their product, write the horizontal multiplier as Pt, and use A=672,D=275 in the normalized gap-one equation. The weaker horizontal condition P divides the multiplier. The candidate t-values are the two rails t≡±r mod D, with APr≡1 mod D; exact valuations delete those with one or more primes of the bank dividing t. The ordering in physical shorter-side coordinate agrees with the t-order.

No prime covers two same-rail positions in a run of 2m+1: their distances are jD, 1≤j≤m, and each prime exceeds both m and all prime factors of D. In particular 2m+1 consecutive deletions are impossible by considering the rail with m+1 marks. For 2m positions, write their locations relative to the first as two sets {iD} and {jD+e}, 0≤i,j<m, where e is one of the alternating t-spacings |D−2r|,D−|D−2r|. Each prime must match exactly one position on each rail. A permutation σ and distinct labels q_i work if and only if

    q_i divides (σ(i)−i)D+e,    A r product(q_i)≡1 mod D.

Necessity comes from distances and from the frame. For sufficiency, since D is invertible modulo each q_i, the common translation by multiples of D needed to make all matched positions divisible is a CRT solution. Then translate by arbitrary multiples of the full period to pass every finite shape collision. This is the same marked alignment move as in the [finite-drift prime wheel](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md), with the extra restriction that the chosen labels themselves determine the weak rail spacing. Dropping that restriction would overcount.

For {59,137,229}, r=69 and e=137. The integer t-block starts at 254513119; its six labels in order are 229,59,137,137,59,229. The other bank gives 809,97,37,37,97,809 beginning at t=399230983. In both cases the immediately adjacent t-marks survive the valuation screen. The census counts of distinct banks reaching 2m for m=2…8 are 0,2,6,2,6,23,44. This is not a claim for arbitrary m.

```js
const A=672,D=275,gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
const counts=[],tri=[];
for(let m=2;m<=8;m++){
 const max=m*D-1, P=Array.from({length:max+1},(_,i)=>i).filter(p=>p>24&&prime(p));
 const F=Array.from({length:max+1},(_,i)=>P.filter(p=>i>0&&i%p===0));
 let banks=new Set();
 for(let r=1;r<D;r++)if(gcd(r,D)===1){
  let d=Math.abs(D-2*r);
  for(const e of [d,D-d]){
   function go(i,used,prod,labels){
    if(i===m){if(A*prod*r%D===1)banks.add(labels.slice().sort((a,b)=>a-b).join());return;}
    for(let j=0;j<m;j++)if(!(used>>j&1))for(const p of F[Math.abs((j-i)*D+e)])
      if(!labels.includes(p))go(i+1,used|(1<<j),prod*p%D,[...labels,p]);
   }
   go(0,0,1,[]);
  }
 }
 counts.push(banks.size);if(m===3)tri.push(...banks);
}
if(counts.join()!=="0,2,6,2,6,23,44"||tri.sort().join(";")!=="37,97,809;59,137,229")throw Error([counts,tri]);
```
