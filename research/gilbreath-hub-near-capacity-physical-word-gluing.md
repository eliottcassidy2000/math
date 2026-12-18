# The near-capacity hub phases share one physical word

At the cap-291 hub, borrow the [mandatory and optional offsets and the five physical choice blocks](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). There are 108 words per return, with common advance 60060. Divide offsets by 6 and write M=10010. For one extra prime p, let L be its individual capacity in whole returns. For any integer s≥0 with **p≥M(s+3)**, all permissible initial phases for depth L−s admit **one common physical sequence** of returns. They do not need different choices on their overlaps. This is a one-prime theorem, not a claim that separately permissible primes share a word or that such a word occurs in the prime gaps.

There is also an exact phase-word count. Divide the number of labeled pairs (phase, compatible physical word) at depth L−s by 108^(L−s), and call the quotient Z_s. Then
```
Z_s = (s+1) A + s B .
```
Here A and B are the summed product weights of the top-capacity and one-short gaps among all widest gaps in the projected offset list. In 2,855 of the 2,880 unit classes B=0. The other 25 classes distinguish one-return changes not visible from the widest width alone. At p=31,259 the cap is 1,311. The top gap has weight 1/324; the one-short gap has weight 1/4. At depth 1,310 the two shifted top phases and one newly available phase yield **Z_1/Z_0=83**. The ratio of *unnormalized* phase-word counts is 83/108. The same normalized ratio occurs throughout the class p≡1229 mod 10010, subject to the stated p bound.

## Retain the marked gap and the physical block

Put a=p^(-1) mod M. The forbidden index for offset o is r_o=(k_o p−o)/M, where k_o=a o mod M with k_M=M for the right boundary. For two successive mandatory offsets o,t, write D_g=k_t−k_o and δ_g=t−o. The clean length of that gap is (D_g p−δ_g)/M−1. Let D be the greatest D_g and δ* the smallest δ_g among those maximizing D_g. Two widest gaps have δ_g congruent modulo M and lying in an interval of length less than 2M. Their clean lengths therefore differ by at most one. Any narrower gap loses more than p/M−2 to a top gap, so cannot contribute in the stated range.

In any widest gap let d=k_x−k_o for an interior optional offset x. Its forbidden index is separated from both mandatory endpoints by more than p/M−1. Hence **all** such optional offsets remain inside every length-(L−s) window there. They hit different returns in that window, so its normalized word count is the product over interior optional offsets of (number of block choices avoiding x)/(block size). A top gap supplies s+1 windows and a one-short gap s. This proves the phase-word count without equating phases to words or assuming a unique widest gap.

For a starting shift j inside a gap, the optional restriction acts at physical slot
```
(d p+o−x)/M−1−j
```
of its proposed word. Two restrictions at the same physical slot necessarily have the same d: otherwise their d terms differ by at least p/M, whereas their remaining terms differ by less than 2+s. They can conflict only if they also name the same choice block. Thus form a more restrictive joint test: group **all** optional restrictions from all widest gaps by (d, block), ignoring intercept and shift. The exact board census finds 9,598 such groups across all unit classes, eight double groups, and no larger group. Every group has a nonempty intersection of its physical choice masks. At each slot and block choose from the intersection of the actual hitting masks; the coarser group guarantees it is nonempty. Stitch the chosen physical blocks into one common word. This is a cross-phase statement for the same prime, not an independence assumption.

The [aliquot composition carrier](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session83_aliquot_divisor_grammar_20261028/CARRIER_AND_144_BRIDGE.md) suggests retaining the labels on the product factors, not just their sizes. The [joint final-band scan](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-final-band-adjacent-scale-joint-law.md) separates counts from exact overlap information, while the [sparse hub bank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-hub-sparse-near-threshold-prime-bank.md) separates selecting a phase per prime from requiring a witness across phases of the same prime. The exact test used here is mask intersection after alignment, not comparing marginal counts.

## Exact finite replay of the residue classification

Offsets are the divided common list and the 77 optional triples (offset, block, allowed mask) from the five-block source. This check is independent of the size of the tested prime.

```js
const M=10010;
const O=[0,82,110,133,210,282,300,323,400,482,510,533,610,692,720,753,840,922,950,973,1050,1132,1160,1183,1260,1342,1370,1393,1470,1542,1560,1583,1660,1742,1770,1793,1870,1952,1980,2003,2080,2162,2190,2213,2290,2372,2400,2433,2520,2612,2650,2693,2790,2882,2920,2953,3040,3122,3150,3173,3250,3332,3360,3900,3982,4010,4033,4110,4192,4220,4253,4340,4432,4470,4513,4610,4702,4740,4773,4860,4942,4970,4993,5070,5152,5180,5720,5802,5830,5853,5930,6012,6040,6063,6140,6222,6250,6283,6370,6462,6500,6543,6640,6732,6770,6803,6890,6972,7000,7023,7100,7182,7210,7540,7622,7650,7673,7750,7832,7860,7883,7960,8042,8070,8103,8190,8282,8320,8363,8460,8552,8590,8623,8710,8792,8820,8843,8920,9002,9030,9360,9442,9470,10010];
const R=[[3383,0,4],[3460,0,4],[3542,0,4],[3570,0,4],[3593,0,6],[3670,0,6],[3752,0,6],[3780,0,6],[3813,0,6],[3603,0,5],[3690,0,1],[3772,0,1],[3800,0,1],[3823,0,1],[3393,0,3],[3480,0,3],[3562,0,3],[3590,0,3],[3613,0,3],[5203,1,4],[5280,1,4],[5362,1,4],[5390,1,4],[5413,1,6],[5490,1,6],[5572,1,6],[5600,1,6],[5633,1,6],[5423,1,5],[5510,1,1],[5592,1,1],[5620,1,1],[5643,1,1],[5213,1,3],[5300,1,3],[5382,1,3],[5410,1,3],[5433,1,3],[7233,2,2],[7310,2,2],[7392,2,2],[7420,2,2],[7453,2,2],[7243,2,1],[7330,2,1],[7412,2,1],[7440,2,1],[7463,2,1],[9053,3,2],[9130,3,2],[9212,3,2],[9240,3,2],[9273,3,2],[9063,3,1],[9150,3,1],[9232,3,1],[9260,3,1],[9283,3,1],[9493,4,4],[9570,4,4],[9652,4,4],[9680,4,4],[9703,4,6],[9780,4,6],[9862,4,6],[9890,4,6],[9923,4,6],[9713,4,5],[9800,4,1],[9882,4,1],[9910,4,1],[9933,4,1],[9503,4,3],[9590,4,3],[9672,4,3],[9700,4,3],[9723,4,3]];
const gcd=(a,b)=>b?gcd(b,a%b):a, bg=(a,b)=>b?bg(b,a%b):a;
const hist={}, ratio={};let groups=0, doubles=0, bad=0,peak=0,record=null;
for(let a=1;a<M;a++)if(gcd(a,M)===1){
 const S=O.map(o=>[o===M?M:a*o%M,o]).sort((x,y)=>x[0]-y[0]);
 const G=S.slice(1).map(([v,t],i)=>({k:S[i][0],D:v-S[i][0],d:t-S[i][1],o:S[i][1]}));
 const D=Math.max(...G.map(g=>g.D)),H=G.filter(g=>g.D===D),best=Math.min(...H.map(g=>g.d));
 const masks=new Map(), weights=[];
 for(const g of H){
  let n=1n,e=1n;
  for(const [o,b,mask] of R){
   const q=a*o%M-g.k;if(q<=0||q>=D)continue;
   let key=q*5+b;const m=masks.get(key)??[];
   m.push(mask);masks.set(key,m);
   n*=BigInt((mask&1)+((mask>>1)&1)+((mask>>2)&1));e*=BigInt([3,3,2,2,3][b]);
  }
  const f=bg(n,e);weights.push([n/f,e/f,g.d===best]);
 }
 groups+=masks.size;
 for(const m of masks.values()){if(m.length===2)doubles++;peak=Math.max(peak,m.length);if(!m.reduce((x,y)=>x&y))bad++;}
 const w=H.filter(g=>g.d===best).length,k=H.length+":"+w;hist[k]=(hist[k]??0)+1;
 const den=weights.reduce((s,[n,d])=>s*d,1n);let A=0n,B=0n;for(const [n,d,w] of weights){if(w)A+=n*(den/d);else B+=n*(den/d);}
 const f=bg(2n*A+B,A),key=(2n*A+B)/f+"/"+A/f;ratio[key]=(ratio[key]??0)+1;
 if(key==="83/1")record={a,D,weights:weights.map(([n,d,w])=>[String(n),String(d),w])};
}
console.log({groups,doubles,bad,peak,hist,ratio,record});
if(groups!==9598||doubles!==8||bad||peak!==2||ratio["2/1"]!==2855||ratio["83/1"]!==1||
 JSON.stringify(record)!=='{"a":8829,"D":420,"weights":[["1","4",false],["1","324",true]]}')throw Error("marked gap census");
```
