# Compress the terminal-prime certificate by keeping only useful triple reads

The [terminal prime-label cube](https://github.com/eliottcassidy2000/abstract-structures/blob/66578186746487a0eddf3b4702b4a2a933cafd86/abstract-concepts/gilbreath-terminal-origin-sparse-prime-label-cube.md) uses 299 mod-4 ending bits **besides the actual gap size**, to screen the newest gap on the first million prefixes. Keep its 79 degree-at-most-two label reads. Instead of using all 220 triple masks, select a fixed subpanel:

| Range of terminal origins | Extra triple masks | Total ending bits | Maximum residual after just the 79-bit panel |
|---|---:|---:|---:|
| First 1,000,000 | 57 | **136** | 41 |
| First 2,000,000 | 81 | **160** | 64 |

The endpoint of the second scan is prime 32,452,883. The panels certify that the newest gap cannot supply wall height above 1 at **every** endpoint in its stated range. The panels may be applied after the pair stage only on its unresolved origins: 2,509 in the first million and 6,843 in the first two million. The 57-mask panel was selected from the first million; frozen and tested on the next million independently, it misses **75** there. The 81-mask panel was then fitted on all two million. No extrapolation or optimality claim follows.

## Method and bounds

At origin j the h-th sibling parity is B_h(j)=XOR_{u⊆h} c_(j−u), using binary submasks and omitted if h>j. A terminal origin needs at least a_j−1 units of toll to exclude height above 1. After the singleton and pair steps, let d_j be the positive residual at an unresolved j. A candidate triple mask adds exactly one new label at its own address h (its seven proper submasks are already known), and one unit of certificate at exactly the origins where B_h(j)=1. Thus the finite optimization is a genuine **multicover**, with demand d_j at each unresolved origin. This is not a union-cover problem: one marked origin with residual 64 already forces at least 64 triple masks for the second range when the pair bank and candidate form are fixed.

The panels below greedily maximize sum_j d_j² B_h(j) over currently positive residuals, then remove unnecessary selected masks in reverse order. That heuristic only finds the panels; the independent deterministic verification is the direct read in the replay. Cost counts distinct ending bits rather than arrows, labels across different origins, or primality tests. The result concerns the terminal origin only, not the [parity-only barrier for a wall-wide bound](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md) or the different [permanent bounded-budget certificate](https://github.com/eliottcassidy2000/math/blob/036d00321d12833b9ad2ddad41b98f42a825df0f/research/gilbreath_terminal_band_prime_label_rank_permanent_deadlines_20261214.md).

Atlas inputs: the [earned sparse prime-label cube](https://github.com/eliottcassidy2000/abstract-structures/blob/66578186746487a0eddf3b4702b4a2a933cafd86/abstract-concepts/gilbreath-terminal-origin-sparse-prime-label-cube.md) identifies the candidate sensors; the [exact disjoint shell budget](https://github.com/eliottcassidy2000/abstract-structures/blob/a79b2772f02a9f6a908855fc7ba3b8b9f49c8070/abstract-concepts/gilbreath-top-degree-prime-label-shell-budget.md) forces the distinction between an exact readout and a threshold certificate; the [crown edge ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/twin-thinning-ternary-product-crown.md) suggests pricing useful overlap but preserving each demand separately.

## Independent replay

```js
const small=[1216,2060,2308,70,268,296,289,1156,140,2208,521,2564,21,2576,2113,1057,1048,292,168,2177,280,2561,578,74,2568,2240,26,448,1284,145,133,2084,1060,772,1568,14,261,290,1792,2054,776,81,273,2192,2120,321,265,196,2096,100,164,42,50,1408,3136,146,7], large=[1282,266,1312,1154,1216,776,2208,392,578,3328,1284,2096,69,1160,608,21,133,261,536,1408,50,1060,2336,2816,529,14,1168,152,26,35,1041,1092,448,1036,1568,592,67,385,1034,7,2240,577,560,274,19,164,196,2128,772,1064,2113,2178,2058,134,140,2305,518,28,70,1030,22,98,3074,1344,2576,41,1029,193,1027,2688,2180,273,1288,1792,1044,194,304,168,104,13,25];
const N=2000000,P=32500000;
const sieve=new Uint8Array(P+1),p=[];
for(let i=2;i*i<=P;i++)if(!sieve[i])for(let j=i*i;j<=P;j+=i)sieve[j]=1;
for(let i=3;i<=P&&p.length<=N;i+=2)if(!sieve[i])p.push(i);
if(p.length!==N+1||p.at(-1)!==32452883)throw Error("sieve");
const c=Uint8Array.from(p,x=>(x>>1)&1),base=[];
const pop=x=>x?1+pop(x&(x-1)):0;
for(let h=1;h<4096;h++)if(pop(h)<=2)base.push(h);
const subsets=h=>{const t=[];for(let u=h;;u=(u-1)&h){t.push(u);if(!u)return t}};
function checkPanel(a,n){
 if(new Set(a).size!==n||a.some(h=>pop(h)!==3))throw Error("panel");
 return a.map(h=>[h,subsets(h)]);
}
const L=checkPanel(small,57),R=checkPanel(large,81);
const sum=(S,j)=>{let q=0;for(const [h,T] of S)if(j>=h){let b=0;for(const u of T)b^=c[j-u];q+=b;}return q};
const Q=base.map(h=>[h,subsets(h)]);
let e1=0,e2=0,s1=0,s2=0,big=0,max1=0,max2=0;
for(let j=0;j<N;j++){
 const d=(p[j+1]-p[j])/2-1-sum(Q,j);
 if(d<=0)continue;
 e2++;max2=Math.max(max2,d);
 const bad=sum(L,j)<d;
 if(j<1000000){e1++;max1=Math.max(max1,d);if(bad)s1++;}
 else if(bad)s2++;
 if(sum(R,j)<d)big++;
}
if([e1,e2,s1,s2,big,max1,max2].join()!=="2509,6843,0,75,0,41,64")throw Error("counts");
```
