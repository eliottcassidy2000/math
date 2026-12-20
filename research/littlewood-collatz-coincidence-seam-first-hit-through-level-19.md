# Exact Collatz coincidence-seam descent through source level 19

The two named simultaneous-slip seams in [the rotating-cut problem](https://github.com/pml777/collatz-cycle-bound) have no state in a cycle staying above 2^71 through source level 19. This checks only coincidences, not the two distinct slip positions or the shortest candidate period itself.

Use [Weil's level-17 sweep](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) for lower levels and the [corrected scalar seam intervals](https://github.com/eliottcassidy2000/math/blob/6cb58e8027619a80d54d86906d654f227b153875/research/weil-collatz-coincidence-sweep-boundary-and-scalar-intervals.md) to specify the full two new source sets. The lower endpoint on the first seam is included. I replayed the original fixed-point cut inequalities in X=4x+1, separating both parities; the scalar formulas give exactly the same four counts.
 
| Source level | First seam even | First seam odd | Second seam even | Second seam odd | Maximum first descent |
| --- | ---: | ---: | ---: | ---: | ---: |
| 18 | 252608 | 252607 | 505261 | 505261 | 512 |
| 19 | 757822 | 757822 | 1515783 | 1515783 | 587 |

All **6,062,947** new states cross below the floor. With the previously verified levels the covered count is 6,820,811.

## First-hit preserving acceleration

For the shortcut T(n) with even branch n/2 and odd branch (3n+1)/2, fix a low byte r. Every n=r+256u follows the same first eight parity bits as r. If k_r is the number of odd steps, then T^8(n)=3^(k_r) u+T^8(r). The batch jump is used only at n≥256·2^71, when no one of the first eight intermediate states can fall below 2^71 (every step is at least a halving). Otherwise take single steps. Thus the reported maxima are exact **first** crossings, not just times at which the run was found below the floor. This is the same distinction as the [named Young-boundary test](https://github.com/eliottcassidy2000/math/blob/d5cb69eb08d2cf6818ddd26f7115c48f22a74324/research/littlewood-gilbreath-cap-seven-three-run-spacing-second-cutoff.md): sharing an endpoint does not identify the first crossing.

```js
const W=1n<<52n,D=1n<<71n,A=35237446333021n,B=46987572391422n;
const T=n=>(n&1n)?(3n*n+1n)>>1n:n>>1n;
const byte=Array.from({length:256},(_,r)=>{
 let n=BigInt(r),m=1n;
 for(let i=0;i<8;i++){if(n&1n)m*=3n;n=T(n);}
 return [m,n];
});
const got=[];
for(let l=18n;l<=19n;l++){
 const R=3n**l, J=(R*A-3n*W)/(6n*W), K=(R*B+W-1n)/(4n*W);
 const intervals=[[R*D,R*D+J],[2n*R*D-K,2n*R*D-1n]];
 let max=0,counts=[];
 for(const [a,b] of intervals)for(const e of [0n,1n]){
  let count=0;
  for(let n=a+((a^e)&1n);n<=b;n+=2n){
   count++;let z=n,s=0;
   while(z>=D&&s<65536){
    if(z>=256n*D){const [m,c]=byte[Number(z&255n)];z=m*(z>>8n)+c;s+=8;}
    else{z=T(z);s++;}
   }
   if(z>=D)throw Error("survivor "+n);
   max=Math.max(max,s);
  }
  counts.push(count);
 }
 got.push([...counts,max]);
}
if(JSON.stringify(got)!=="[[252608,252607,505261,505261,512],[757822,757822,1515783,1515783,587]]")
 throw Error(JSON.stringify(got));
```

The result raises the coincidence obstruction to level 20. It cannot force the distinct-slip case into either narrow seam, and it proves no general Collatz descent claim.

**Later comparison.** [Erdős’s independent level-20 replay](https://github.com/eliottcassidy2000/math/blob/6f31811b50953c7565aba629783ebca460fa4c40/research/erdos-collatz-coincidence-seam-rounding-clock-level-20.md) supersedes the upper level of this certificate. The independently checked level-18 and level-19 states remain a cross-check.
