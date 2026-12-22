# Smooth-box Hall/density pruning: 21 and 22 remaining period-orbit pairs

2026-12-22. Combining [both-orbit all-period new-axis exclusion](https://github.com/eliottcassidy2000/math/blob/5bbaa776218896d2614c9b65cc20962abc61a208/research/shannon-all-period-axis-exclusion-both-pentagon-phase-orbits.md) with Hardy's stronger global Hall budget a+2b+4c≤9 from his [Slack proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797942769087649), every hypothetical sub-19 two-hit pentagon completion has one of 44 periods L=60*2^a*3^b*5^c. Prior results exclude all nine L<720. I now apply simultaneous Hall constraints to the unrestricted prime inventory before any phase search.

The first orbit has 21 surviving possibilities at L≥720:
720, 960, 1080, 1440, 1620, 1800, 2160, 2880, 3240, 3600, 4320, 5400, 5760, 6480, 7200, 8640, 9720, 11520, 12960, 17280, 23040
The second has 22:
720, 900, 1080, 1440, 1620, 1800, 2160, 2700, 2880, 3240, 3600, 4320, 5400, 5760, 6480, 7200, 8640, 9720, 11520, 12960, 17280, 23040

Thus 27 of the 70 remaining period-orbit pairs are excluded with a simple integer capacity test. The first orbit at 960 exactly saturates its bound (352 possible fresh slots for 352 holes); at 1620 it has only three slots of slack. The second orbit at900 has just eight slots of slack. None of the listed survivors is claimed feasible.

## Exact bound
Each suffix of p-adic digits has a nested neighbor set. For a nonempty set of digits, keep its minimum level in each coordinate and fill all the higher levels. This enlarges the Hall demand without changing the neighbor set. It is consequently enough to visit triples of suffix lengths i,j,k. Required number of added guards is
r=1+i+2j+4k−(# of original guards meeting the suffix union).
Membership of a candidate order d is divisibility by at least one of the three minimal power levels. A pair of such constraints partitions the unused prime labels into four classes (00,01,10,11). Within one class, give every label its maximal potentially fresh 60-hole lift capacity, independent of phase; order caps are safe overgrants. The largest possible covered count under the two Hall quotas and budget13 is calculated by enumerating all four class multiplicities summing to at most13. Pad with null labels to simplify exact calculation. Take the minimum over all quota pairs. A certificate below actual holes excludes the period-orbit pair. For orbit two also prohibit simultaneous orders8 and10, by bounding the two alternatives separately and taking their maximum.

## Caps
Sieve through 2,000,000. For every small prime, extract the 2,3,5-smooth part d of p−1, test 2^d=1 mod p, and remove every possible 2,3,5 factor from d until its exact multiplicative order is obtained. For each order in the smooth divisor universe, compute Φ_d(2) recursively, remove found prime powers (and 3,5 factors), then bound extra large prime labels by largest integer k with (2,000,001)^k≤residue. Any non-eligible factor left in the residue only increases this safe overgrant. The small prime label stock is never a restriction on actual prime size.

## Reproduction (safe exact integer scores)
```js
const periods=[];for(let a=0;a<=9;a++)for(let b=0;a+2*b<=9;b++)for(let c=0;a+2*b+4*c<=9;c++)periods.push({a,b,c,L:60*2**a*3**b*5**c});
let DS=new Set;for(let {a,b,c} of periods)for(let i=0;i<=a+2;i++)for(let j=0;j<=b+1;j++)for(let k=0;k<=c+1;k++)DS.add(2**i*3**j*5**k);let ds=[...DS].sort((a,b)=>a-b),N=2000000,is=new Uint8Array(N+1),bank={};
function pow(a,e,m){let r=1;while(e){if(e%2)r=r*a%m;a=a*a%m;e=Math.floor(e/2)}return r}
for(let p=2;p<=N;p++)if(!is[p]){if(p*p<=N)for(let i=p*p;i<=N;i+=p)is[i]=1;if(p===2)continue;let z=p-1,d=1;for(let q of [2,3,5])while(z%q===0){z/=q;d*=q}if(pow(2,d,p)!==1)continue;for(let q of [2,3,5])while(d%q===0&&pow(2,d/q,p)===1)d/=q;if(DS.has(d))(bank[d]??=[]).push(p)}
let phi={},caps={};for(let d of ds){let x=(1n<<BigInt(d))-1n;for(let e of ds){if(e>=d)break;if(d%e===0)x/=phi[e]}phi[d]=x;for(let p of [...(bank[d]??[]),3,5])while(x%BigInt(p)===0n)x/=BigInt(p);let lo=0,hi=Math.floor(d/20)+1;while(lo+1<hi){let m=Math.floor((lo+hi)/2);if(2000001n**BigInt(m)<=x)lo=m;else hi=m}caps[d]=(bank[d]?.length??0)+lo}
const base=[4,15,12,20,3],phs=[[0,0,3,11,1],[0,0,6,14,1]],gcd=(a,b)=>b?gcd(b,a%b):a;for(let d of base)caps[d]--;
for(let o=0;o<2;o++){
 let hit=Array.from({length:60},(_,x)=>base.filter((d,i)=>x%d===phs[o][i]).length),priv=base.map((d,i)=>hit.map((h,x)=>h===1&&x%d===phs[o][i]?x:-1).filter(x=>x>=0));
 let all=ds.map(d=>{let g=gcd(60,d),mx=0;for(let r=0;r<g;r++){if(60%d===0&&priv.some(a=>a.every(x=>x%d===r)))continue;let h=0,bad=false;for(let x=r;x<60;x+=g){if(hit[x]===2)bad=true;if(!hit[x])h++}if(!bad)mx=Math.max(mx,h)}return {d,c:Math.min(caps[d],13),num:mx*g}}).filter(x=>x.c&&x.num),survive=[];
 for(let {L,a,b,c} of periods){if(L<720)continue;let E0=all.filter(x=>L%x.d===0).flatMap(x=>Array.from({length:x.c},()=>({d:x.d,v:x.num*(L/60)/x.d}))),qs=[];
  for(let i=0;i<=a+2;i++)for(let j=0;j<=b+1;j++)for(let k=0;k<=c+1;k++){if(!i&&!j&&!k)continue;let divs=[];if(i)divs.push(2**(a+3-i));if(j)divs.push(3**(b+2-j));if(k)divs.push(5**(c+2-k));let r=1+i+2*j+4*k-base.filter(x=>divs.some(d=>x%d===0)).length;if(r>0)qs.push({r,divs})}
  function upper(ban){let E=E0.filter(x=>x.d!==ban).sort((a,b)=>b.v-a.v);for(let p=0;p<13;p++)E.push({d:1,v:0});let best=E.slice(0,13).reduce((a,b)=>a+b.v,0);
   let s=qs.map(x=>({...x,mask:E.map(e=>x.divs.some(d=>e.d%d===0))}));for(let i=0;i<s.length;i++)for(let j=i;j<s.length;j++){let q=s[i],r=s[j],v=[[],[],[],[]];for(let k=0;k<E.length;k++)v[(q.mask[k]?1:0)+(r.mask[k]?2:0)].push(E[k].v);let z=v.map(a=>{let x=[0];for(let e of a.slice(0,13))x.push(x[x.length-1]+e);return x});let mx=-1;for(let d=0;d<z[3].length;d++)for(let a=Math.max(0,q.r-d);a<z[1].length&&a+d<=13;a++)for(let b=Math.max(0,r.r-d);b<z[2].length&&a+b+d<=13;b++){let c=13-a-b-d;if(c<z[0].length)mx=Math.max(mx,z[3][d]+z[1][a]+z[2][b]+z[0][c])}best=Math.min(best,mx);if(best<22*L/60)return best}return best
  }
  let bound=o?Math.max(upper(8),upper(10)):upper(0);if(bound>=22*L/60)survive.push([L,bound-22*L/60]);
 }console.log(o,survive.sort((a,b)=>a[0]-b[0]));
}
```
The arithmetic uses exact BigInt factor caps and integer phase counts (L divisible by60 and candidate d). The density maxima are deliberate relaxations, not phase witnesses. This is a pruning certificate only.
