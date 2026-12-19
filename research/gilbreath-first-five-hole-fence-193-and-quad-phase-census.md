# Mixed Gilbreath adjacency fences: first five needs 193

This extends the [shared 131-fence on the nearest admissible mixed quadruple](https://github.com/eliottcassidy2000/abstract-structures/blob/114d6091bb3804622725b77390d62db60b9203b8/concepts/local-update-global-read/gilbreath-first-mixed-quad-shared-fence-131.md) and the [five-block marked wheel threshold](https://github.com/eliottcassidy2000/math/blob/32969128af31ad22c731bd162a863ba77adeddc4/research/erdos-gilbreath-mixed-five-block-wheel-threshold.md).

* The nearest jointly admissible five (B,c,C,a,C) has no shared 191-fence. At 193 it has exactly **493,146,823,260** CRT phase classes modulo 193#. There are **19 remaining holes** after stripping all forced residues; the last forced prime is 79.
* At each of the 26 admissible four-block placements through start spread 10^12 in the [four-block census](https://github.com/eliottcassidy2000/math/blob/9ddc17122e072151a2fbef45c556f7ea06118116/research/gilbreath-mixed-four-block-eight-prime-test-bank.md), the first-cap distributions are 131:2, 139:8, 149:6, 151:4, 167:2, 179:4. The new column in the replay gives the **number of surviving phases at each first cap**, which differs enormously even at equal caps. In particular four of the eight 139 cases have just 12 phases, and at 179 the counts are 26,551,931,192,480 or 6,540,885,143,744.
* These are bounded certificates on the composite-hole requirement inside each tape only. They say nothing about primality at the marked positions beyond avoiding small divisors, and impose no composite requirement on the gaps **between** tapes. The 193 obstruction concerns this particular nearest admissible five, not every possible five.

## Certificate

Each prime safely contributes one subset of guarded holes. Compute its multiplicity histogram (including the empty subset) and convolve under union. If the union of all future possible guards cannot complete a state, discard it. A singleton safe residue is compulsory and its holes can be removed before convolving. For the caps tested and their immediate prime predecessors, every forced prime is already present. The Chinese remainder theorem identifies successful choices of one residue per prime with distinct global phase classes, so identical masks must be counted with their multiplicities, not deduplicated without weights.

The replay tests both the listed cap and its immediate predecessor for every placement. Tape ordering is A,B,C,a,b,c. All positions in the replay are exact integers below 2^53; phase multiplicities use BigInt.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[
[[0,0,5,5],[0,219969569820,270150898386,387720840876],131,"192"],
[[0,0,5,2],[0,508428650730,755377890636,941392904578],179,"26551931192480"],
[[0,1,5,2],[0,508428650730,755377890636,941392904578],179,"6540885143744"],
[[1,0,2,1],[0,293813309790,432964253848,873408586050],167,"7067922774528"],
[[2,2,3,3],[0,117569942490,167751271058,387720840878],131,"192"],
[[2,2,3,5],[0,117569942490,167751271058,508249997498],139,"12"],
[[2,2,4,5],[0,117569942490,167751271058,508249997498],139,"12"],
[[2,0,5,5],[0,340498726442,390680055008,508249997498],139,"12"],
[[2,1,5,5],[0,340498726442,390680055008,508249997498],139,"12"],
[[2,4,5,2],[0,167751271058,508249997498,835705891020],149,"763488"],
[[2,3,5,5],[0,50181328568,390680055008,894423755468],149,"192"],
[[2,4,5,5],[0,50181328568,390680055008,894423755468],151,"276"],
[[2,2,0,5],[0,503743700460,844242426902,894423755468],149,"192"],
[[2,2,1,5],[0,503743700460,844242426902,894423755468],151,"276"],
[[2,5,5,0],[0,179411107118,747628647008,901800387362],139,"432"],
[[2,5,5,1],[0,179411107118,747628647008,901800387362],139,"288"],
[[2,4,3,0],[0,77175565838,668594764208,943295661182],149,"217728"],
[[2,4,3,1],[0,77175565838,668594764208,943295661182],151,"29901312"],
[[3,2,2,5],[0,154171740352,722389280242,901800387360],139,"432"],
[[3,0,1,5],[0,274700896974,866120095344,943295661180],149,"217728"],
[[4,5,3,4],[0,440444332200,579595276260,873408586050],167,"7067922774528"],
[[4,2,2,5],[0,154171740352,722389280242,901800387360],139,"288"],
[[4,0,1,5],[0,274700896974,866120095344,943295661180],151,"29901312"],
[[5,2,1,5],[0,327455893522,667954619964,835705891020],149,"763488"],
[[5,2,3,3],[0,186015013942,432964253850,941392904580],179,"26551931192480"],
[[5,2,4,3],[0,186015013942,432964253850,941392904580],179,"6540885143744"],
[[1,5,2,3,2],[0,248064704256,3912766840108,4668144730746,4960857143368],193,"493146823260"]
];
const P=Array.from({length:192},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
function count(P,R,U,cap){
 const F=(1<<U.length)-1;
 const G=P.flatMap((p,i)=>{if(p>cap)return [];const a=new Map();for(const r of R[i]){const b=U.reduce((m,x,k)=>m|((x+r)%p===0?1<<k:0),0);a.set(b,(a.get(b)||0n)+1n)}return [[...a]]});
 const suf=[0];for(let i=G.length-1;i>=0;i--)suf.unshift(G[i].reduce((m,[b])=>m|b,suf[0]));
 let cur=new Map([[0,1n]]);
 for(let i=0;i<G.length;i++){const nxt=new Map();for(const [b,w] of G[i])for(const [m,u] of cur){const q=b|m;if((q|suf[i+1])===F)nxt.set(q,(nxt.get(q)||0n)+w*u)}cur=nxt;if(!cur.size)return 0n}
 return cur.get(F)||0n
}
for(const [w,h,c,expected] of rows){
 const A=w.flatMap((j,i)=>X[j].map(x=>h[i]+x));
 const H=w.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1)
   .filter(k=>!X[j].includes(k)).map(x=>h[i]+x));
 const R=P.map(p=>{
  const B=new Set(A.map(x=>(p-x%p)%p));
  return Array.from({length:p},(_,r)=>r).filter(r=>!B.has(r));
 });
 const prev=P[P.indexOf(c)-1], relevant=P.filter(p=>p<=c);
 if(relevant.some((p,i)=>!R[i].length || (p>prev&&R[i].length===1)))throw Error("reduction");
 const U=H.filter(x=>relevant.every((p,i)=>R[i].length!==1||(x+R[i][0])%p));
 if(U.length>=31)throw Error("mask width");
 if(w.length===5&&(U.length!==19||Math.max(...relevant.filter((_,i)=>R[i].length===1))!==79))
  throw Error("five-hole reduction");
 if(count(P,R,U,prev)!==0n||count(P,R,U,c)!==BigInt(expected))throw Error([w,h,c]);
}
```
