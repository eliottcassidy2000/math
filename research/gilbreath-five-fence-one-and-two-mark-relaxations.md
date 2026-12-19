# Sharp mark-relaxation budget for the nearest mixed five

On the [nearest admissible five](https://github.com/eliottcassidy2000/math/blob/32969128af31ad22c731bd162a863ba77adeddc4/research/erdos-gilbreath-mixed-five-block-wheel-threshold.md) hold every original interior hole fixed, but allow a small number of prime marks to go untested. A relaxed mark is **unconstrained**, not a new hole. The exact first available guard cap is **193 → 173 → 163** as the mark relaxation budget increases from zero to one to two. At 173 exactly four single marks work, at global offsets 66, 3912766840356, 4960857143418, 4960857143440. At 163 there are 17 working unordered pairs (no common member); at 167 there are 70. For example, relaxing offsets 250 and 3912766840356 suffices at 163: these are the local 250 mark of the first block and the local 248 mark of the third block.

The [full fence count](https://github.com/eliottcassidy2000/math/blob/da484a03c17ab50bac3c8f7fa25b3bb487cb0e31/research/gilbreath-first-five-hole-fence-193-and-quad-phase-census.md) and [the hole-deletion analysis](https://github.com/eliottcassidy2000/math/blob/6b34055098380185ee8c85f7d70d6bedb7241d22/research/erdos-gilbreath-nearest-mixed-five-hole-fence.md) hold the prime marks fixed. Dropping the difficult hole allows a 173-fence; *keeping* it and relaxing two marks lowers the cap farther. This separation is about the bounded CRT observer, not changes to actual consecutive primes.

## Exact certificate

For the difficult hole x, any used prime p demands relaxation of all marks congruent to x mod p. These are called its blockers. Enumerate sets of one or two marks containing all blockers of at least one candidate p. This is complete because every legal fence must cover x. Rebuild the safe residues and strip forced holes for each candidate. The union DP may use only the inclusion-maximal masks per prime, since this is a feasibility test and extra coverage never hurts. The negative check at the preceding prime proves each stated minimum.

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
function dp(P,R,U,cap){
 const F=(1<<U.length)-1;
 const G=P.flatMap((p,i)=>{if(p>cap)return [];const a=[...new Set(R[i].map(r=>U.reduce((m,x,k)=>m|((x+r)%p===0?1<<k:0),0)))].sort((a,b)=>b-a);return [a.filter((b,j)=>!a.slice(0,j).some(c=>(b|c)===c))]});
 const suf=[0];for(let i=G.length-1;i>=0;i--)suf.unshift(G[i].reduce((m,b)=>m|b,suf[0]));
 let cur=new Set([0]);
 for(let i=0;i<G.length;i++){const nxt=new Set();for(const b of G[i])for(const m of cur){const q=b|m;if(q===F)return true;if((q|suf[i+1])===F)nxt.add(q)}cur=nxt;if(!cur.size)return false;}
 return false
}
function relax(P,A,H,cap){
 const R=P.map(p=>{let B=new Set(A.map(x=>(p-x%p)%p));return Array.from({length:p},(_,r)=>r).filter(r=>!B.has(r))});
 const U=H.filter(x=>P.every((p,i)=>p>cap||R[i].length!==1||(x+R[i][0])%p));
 return {R,U}
}
const [w,h]=rows.at(-1);
const A=w.flatMap((j,i)=>X[j].map(x=>h[i]+x));
const H=w.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1)
  .filter(k=>!X[j].includes(k)).map(x=>h[i]+x));
const x=h[3]+130;
function test(cap,k){
 const pp=P.filter(p=>p<=cap), pool=new Map();
 function add(S){S=[...S].sort((a,b)=>a-b);pool.set(String(S),S);}
 for(const p of pp){
  const B=A.filter(y=>(x-y)%p===0);
  if(!B.length)throw Error("unexpected hole guard");
  if(B.length===k)add(B);
  else if(k===2&&B.length===1)for(const a of A)if(a!==B[0])add([a,B[0]]);
 }
 return [...pool.values()].filter(S=>{
  const {R,U}=relax(pp,A.filter(a=>!S.includes(a)),H,cap);
  if(U.length>=31)throw Error("mask width");
  return dp(pp,R,U,cap);
 });
}
if(test(167,1).length||test(173,1).length!==4||
   test(157,2).length||test(163,2).length!==17||test(167,2).length!==70)
 throw Error("relaxation frontier");
```
