# Free odd corners have a divisible cone, but the path must stay anchored

This follows the [1,311-corner tariff for prospective wall failures](https://github.com/eliottcassidy2000/math/blob/93188ee4010cd530ac07b53c7f5c854cad6ee2f9/research/gilbreath-prime2-turning-route-pascal-tariff-and-free-corners.md). It identifies the arithmetic information in a zero-loss run and tests it on actual primes.

## The route ideal is exact

For any endpoint-growth path in an integer absolute-difference array, the gcd of the height readings along the path equals the gcd of the entire starting-row input interval. This works at any starting age, and does not require the path to choose the larger parent. One direction follows because an absolute difference preserves divisibility. Conversely, suppose d divides all the path heights. Grow the interval one endpoint at a time. If the old input sites are all multiples of d, all intermediate cells in the one moving-endpoint fold have fixed sibling values divisible by d. The new apex is therefore congruent to either plus or minus the newly exposed input modulo d. Since the new apex is divisible by d, so is that new input. Induction gives the converse.

In particular, during a consecutive zero-loss run at height h, the whole supporting triangle is divisible by h. If the run starts in the raw half-gaps, the supporting primes are all in a single residue class modulo 2h. If the height cap at the starting row is below 2h, every entry of the supported cone lies in {0,h}. The latter is the maximum-type block exploited by inverse arguments, but **an arbitrary zero-loss run alone does not yield two values**: it can have 2h,3h,… in the start row. Also no such h≥2 cone can contain an earlier leading half-gap cell of height 1. In particular a terminal zero-loss run reaching the wall begins strictly after the last earlier wall 1 (otherwise its cone would contain that 1).

## Exact 20-million scan

I tracked the unique larger-parent route of every hot cell on consecutive primes below 20,000,000. For a hot child the larger parent is unique; an odd free corner is counted only after two consecutive zero tolls at equal odd height, with opposite choices of side. The all-binary row is 161. Across all odd hot cells:
- The longest consecutive zero-loss run has **18 steps**, at height 5 and depth 31, with supporting primes 7,770,781 to 7,771,271. Its starting-row cone has top row (5,0,…,0), and its route never turns.
- The maximum number of odd free corners on a whole larger-parent route is **8**, attained within a single height-3 plateau at depth 30, supporting primes 12,156,169 to 12,156,589. The plateau starts at depth 16. Its complete top row is
```
0,0,9,6,0,3,0,0,0,0,0,0,0,0,0.
```
It is divisible by 3 but genuinely not {0,3}-valued. This actual prime example separates the divisible cone from the binary maximum-type block, and a long free run from many free turns. These are interior maxima on a finite scan, not bounds for arbitrary future walls.

```js
function cornerRun(X,limit=400){
 const z=new Uint8Array((X>>4)+1),hit=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!hit(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 const a0=[],p0=[3];let p1=3;
 for(let p=5;p<=X;p+=2)if(!hit(p)){a0.push((p-p1)>>1);p0.push(p);p1=p;}
 const n=a0.length,a=Uint16Array.from(a0),last=new Uint8Array(n),same=new Uint16Array(n),turn=new Uint16Array(n),total=new Uint16Array(n),rec={span:null,run:null,total:null};const by={};
 const check=(type,v,t,i,h)=>{if(!rec[type]||rec[type].v<v)rec[type]={v,t,i,h,p:[p0[i-t],p0[i+1]]};};
 let r;
 for(r=1;r<=limit;r++){
  let high=0;
  for(let i=n-1;i>=r;i--){
   const u=a[i-1],v=a[i],h=Math.abs(u-v);a[i]=h;if(h>high)high=h;
   if(h<2){last[i]=0;same[i]=0;turn[i]=0;total[i]=0;continue;}
   const right=v>u, ix=right?i:i-1, oldLast=last[ix],oldRun=same[ix],oldt=turn[ix],sum=total[ix],d=right?2:1;
   const keep=Math.min(u,v)===0,flag=keep&&(h&1)&&oldLast&&oldLast!==d?1:0;
   total[i]=sum+flag;
   if(keep){same[i]=oldRun+1;turn[i]=oldt+flag;last[i]=d;}else{same[i]=0;turn[i]=0;last[i]=0;}
   if(h&1){check("span",same[i],r,i,h);check("run",turn[i],r,i,h);check("total",total[i],r,i,h);
      if(!by[h]||by[h]<turn[i])by[h]=turn[i];}
  }
  if(high<=1)break;
 }
 return {X,r,n,rec,by};
}
const r=cornerRun(20000000);
if(r.r!==161||r.n!==1270605||r.rec.span.v!==18||r.rec.run.v!==8||r.rec.total.v!==8)
  throw Error(JSON.stringify(r));
console.log(r);
```

## Why the global bound needs the prime-2 anchor

For any length and any prescribed endpoint-growth directions, use the [moving Pascal basis](https://github.com/eliottcassidy2000/math/blob/93188ee4010cd530ac07b53c7f5c854cad6ee2f9/research/gilbreath-prime2-turning-route-pascal-tariff-and-free-corners.md) to prescribe all marks 1 on a binary top row b. To realize the scaled row h·b as a first half-gap difference, take positive raw gaps in {h,2h}: toggle between the values where b=1, and stay where b=0. After one fold the path stays at h and every sibling costs zero. Choosing odd h and alternating directions realizes arbitrarily many free odd turns at bounded raw height. For h a multiple of a fixed odd wheel Q the entire interior tape can be translated into a single allowed residue modulo 2Q. Thus even a strong per-cell turn bound cannot follow from only an unrooted cap and fixed wheel.

For a *fixed finite* such word, conditional on Dickson, an actual consecutive-prime realization is also possible after a positive dilation of all half-gaps by a product of small odd primes. That keeps h odd. To see this, let K be the number of marked sites, take the dilation divisible by every odd prime ≤K, and take all physical offsets even. The marked tuple is then admissible (one residue at the small primes, cardinality below every larger prime). Assign each omitted interior offset its own fresh prime greater than the total span and choose a common start by CRT so the omitted offsets are composite while all marked forms remain admissible. Dickson yields the marked primes in that progression. This does not preserve a uniform height cap as length grows, and makes no counterexample at the leading prime-2 wall.

Thus the practical proof target is an **anchored arrangement bound** on divisible cones, not their blanket absence. The archive transfers were the [cross-row collar mass](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cross-row-collar-mass-fourteen-over-thirty-three.md), the [prime-transition residue cuts](https://github.com/eliottcassidy2000/math/blob/162d189af513d63cb5b004aa1c614375cec74490/research/gilbreath_terminal_prime_transition_robust_cut_20261214.md), and [the reverse-square Collatz address](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): divisibility travels through the actual marked comparisons without identifying an interior meeting with the boundary event.
