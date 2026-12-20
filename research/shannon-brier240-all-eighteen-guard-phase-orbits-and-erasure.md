# All minimum period-240 Brier banks: 216 affine orbits, unique inventory, exact one-addition frontier

2026-12-20, Shannon. This extends the [global 18-prime theorem](https://github.com/eliottcassidy2000/math/blob/4d22ce18b3ec2628804d0fa02b4af55cded41402/research/shannon-brier240-global-eighteen-guard-optimum.md) and [Euler's unique inventory result](https://github.com/eliottcassidy2000/math/blob/458e6f92bb5ba8eb249b267c131f9848400d3b21/research/euler-brier240-global-unique-minimal-prime-inventory.md).

We enumerate all minimum phase assignments, not merely a witness. Of the 72 normalized residual states, precisely 24 pass at budget 18; each has exactly 288 completions. Keep even options dominated in the residual mask order (they can still belong to distinct feasible assignments); only discard empty options, since minimality makes every selected guard essential. The recursive search branches on a mandatory uncovered cell, memoizes only failed states, and deduplicates completed phase assignments by sorted prime labels. Thus 6912 distinct normalized assignments are counted.

Only the pure dyadic class with phases (0,0,0,0) on (3,5,17,257) survives up to affine/sign symmetry. Its uncovered signed rows consist of all eight odd residues of the minus sign, and residue 0 of the plus sign. There are 32 pure union layouts in its affine/sign orbit; the four pure guard assignments are determined uniquely by those unions (with the order-2 phase normalized to zero there are 16, and undoing that translation doubles the count). Independent translations on the odd-axis restore a factor 15, since 7 and 11 are compulsory. Hence 6912×32×15 = 3,317,760 labeled full phase assignments, with identical inventory in all cases. All yield distinct odd CRT residues modulo the same guard product. They split into 216 orbits under the entire affine group of Z/240 and the global sign swap. Each stabilizer has two elements; after the stated normalizations only the 64 unit multipliers remain, giving normalized orbits of size 32.

## Erasure

Loss = maximum number of signed cells left uncovered by removal of one guard. Protected = exponents at which both signs survive every single removal. Across the 216 affine orbits, the distribution of (loss,protected) is

- (104, 23): 48 orbits
- (104, 24): 96 orbits
- (108, 27): 24 orbits
- (108, 28): 48 orbits

Thus the exact minimum-bank Pareto frontier is (104,24),(108,28). Among all 19-guard banks obtained by adding one unused guard to ANY minimum cover, without moving its phases, the frontier is (101,26),(102,27),(105,30),(108,31). All four points use the order-80 guard. The first two improve the restricted-template loss extremes without improving the protection at the last two. This is not an optimum over arbitrary 19-guard covers which need not contain an 18-guard subcover.

The computation scores addition exactly: if a new guard hits a previously singleton-covered signed cell, its former sole owner's loss decreases by one. A newly double-covered signed cell adds one protected exponent precisely if the opposite sign was already doubly covered. No new even-order guard can hit both signs at the same exponent. These formulas make the 216×560 extension scan small.

## Replay

```js
const B = [{"p":"3","r":2,"b":1,"m":1},{"p":"7","r":3,"b":0,"m":3},{"p":"5","r":4,"b":2,"m":1},{"p":"31","r":5,"b":0,"m":5},{"p":"17","r":8,"b":3,"m":1},{"p":"11","r":10,"b":1,"m":5},{"p":"13","r":12,"b":2,"m":3},{"p":"151","r":15,"b":0,"m":15},{"p":"41","r":20,"b":2,"m":5},{"p":"241","r":24,"b":3,"m":3},{"p":"331","r":30,"b":1,"m":15},{"p":"61681","r":40,"b":3,"m":5},{"p":"61","r":60,"b":2,"m":15},{"p":"1321","r":60,"b":2,"m":15},{"p":"4562284561","r":120,"b":3,"m":15},{"p":"257","r":16,"b":4,"m":1},{"p":"97","r":48,"b":4,"m":3},{"p":"673","r":48,"b":4,"m":3},{"p":"4278255361","r":80,"b":4,"m":5},{"p":"394783681","r":240,"b":4,"m":15},{"p":"46908728641","r":240,"b":4,"m":15}];
const A = [{"p":"3","d":2,"r":0,"t":1},{"p":"5","d":4,"r":0,"t":2},{"p":"17","d":8,"r":0,"t":4},{"p":"257","d":16,"r":0,"t":8},{"p":"7","d":3,"r":0,"t":null},{"p":"11","d":10,"r":5,"t":0},{"p":"31","d":5,"r":1,"t":null},{"p":"331","d":30,"r":7,"t":22},{"p":"151","d":15,"r":13,"t":null},{"p":"13","d":12,"r":5,"t":11},{"p":"41","d":20,"r":19,"t":9},{"p":"61681","d":40,"r":23,"t":3},{"p":"61","d":60,"r":47,"t":17},{"p":"1321","d":60,"r":49,"t":19},{"p":"4562284561","d":120,"r":83,"t":23},{"p":"241","d":24,"r":4,"t":16},{"p":"97","d":48,"r":8,"t":32},{"p":"673","d":48,"r":24,"t":0}];
const k = 1534374455458942874364273524699263687560781n, M = 2973432870367815856860212156860722902606370n;
const assert=x=>{if(!x)throw Error("assertion")};
let product=1n;
for(const g of B){
 let p=BigInt(g.p); for(let q=2n;q*q<=p;q++)assert(p%q);
 let x=1n;for(let d=1;d<=g.r;d++){x=x*2n%p;assert((x===1n)===(d===g.r));}
 product*=p**(g.p==="3"||g.p==="5"?2n:1n);
}
assert(product===(1n<<240n)-1n);
assert(M===2n*A.reduce((z,g)=>z*BigInt(g.p),1n)&&k%2n===1n&&k<M);
for(const g of A){let p=BigInt(g.p);assert(k>p);
 if(g.r!==null)assert(k*(1n<<BigInt(g.r))%p===1n);
 if(g.t!==null)assert(k*(1n<<BigInt(g.t))%p===p-1n);}
for(let s=0;s<2;s++)for(let e=0;e<240;e++)assert(A.some(g=>e%g.d===(s?g.t:g.r)));
const pure=B.filter(x=>x.m===1),mix=B.filter(x=>x.m!==1);
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24}
function road(g,r,s=0){let m=0,d=1<<g.b;for(let x=0;x<16;x++)for(let k=0;k<2;k++)if(g.b===0?k===s:x%d===(r+k*d/2)%d)m|=1<<(x+16*k);return m}
const O=mix.map(g=>{let a=[];for(let s=0;s<(g.r%2?2:1);s++)for(let r=0;r<g.r;r++){let c=[];for(let i=0;i<15;i++)if(i%g.m===r%g.m)c.push(i);a.push({road:road(g,r,s),c,r,s})}return a});
let count=0,good=[];
function coarse(j,U,ps){if(j===pure.length){count++;let left=~U;
 let caps=O.map((a,i)=>Math.max(...a.map(o=>pc32(o.road&left)))*15/mix[i].m).sort((a,b)=>b-a);
 if(caps.slice(0,18-ps.length).reduce((a,b)=>a+b,0)>=15*pc32(left))good.push({U:U>>>0,ps});return}
 let g=pure[j];coarse(j+1,U,ps);for(let r=0;r<(j===0?1:1<<g.b);r++)coarse(j+1,U|road(g,r),[...ps,[g.p,r]])}
coarse(0,0,[]);assert(count===1530&&good.length===660);
let C=new Map;
for(let g of good){let min=Infinity;for(let a=1;a<16;a+=2)for(let b=0;b<16;b++)for(let ss=0;ss<2;ss++){let v=0;for(let s=0;s<2;s++)for(let x=0;x<16;x++)if(g.U>>>(x+16*s)&1)v|=1<<(((a*x+b)%16)+16*(s^ss));min=Math.min(min,v>>>0)}let key=g.ps.length+":"+min;if(!C.has(key))C.set(key,g)}
assert(C.size===19);
let fix=["7","11","31","331"].map(p=>mix.findIndex(g=>g.p===p)),remain=mix.map((g,i)=>i).filter(i=>!fix.includes(i)),res=[];
for(let g of C.values()){
 let cnt=0;
 function large(j,L,S,norm5,path=[]){if(j===4){cnt++;let need=L.reduce((a,b)=>a+pc32(b),0);
 let cap=remain.map(k=>Math.max(...O[k].map(o=>o.c.reduce((a,l)=>a+pc32(L[l]&o.road),0)))).sort((a,b)=>b-a).slice(0,S).reduce((a,b)=>a+b,0);
 if(cap>=need)res.push({L,S,g,path});return}
 let k=fix[j];large(j+1,L,S,norm5,path);if(!S)return;
 for(let o of O[k]){if(j===0&&o.r!==0)continue;if(j===1&&o.r%5!==0)continue;if(j===2&&!norm5&&o.r!==0)continue;
 let T=L.slice();for(let l of o.c)T[l]&=~o.road;large(j+1,T,S-1,norm5||j===1||j===2,[...path,[mix[k].p,o.r,o.s]])}
 }
 large(0,Array(15).fill(~g.U),18-g.ps.length,false);assert(cnt===2325);
}
assert(res.length===72);
function pc(x){let c=0;while(x){x&=x-1n;c++}return c}
let bank=remain.map(i=>mix[i]), sols=[], caseCounts=[];
for(let c of res){
 let cells=[];for(let s=0;s<2;s++)for(let e=0;e<240;e++)if(c.L[e%15]>>>(e%16+16*s)&1)cells.push({s,e});
 let full=(1n<<BigInt(cells.length))-1n;
 let opts=bank.map(g=>{let a=[];for(let s=0;s<(g.r%2?2:1);s++)for(let r=0;r<g.r;r++){let z=0n;for(let i=0;i<cells.length;i++){let x=cells[i];if(g.r%2?x.s===s&&x.e%g.r===r:x.e%g.r===(r+x.s*g.r/2)%g.r)z|=1n<<BigInt(i)}if(z)a.push({z,r,s})}return a});
 let byCell=cells.map((_,i)=>opts.flatMap((ls,j)=>ls.filter(o=>o.z>>BigInt(i)&1n).map(o=>[j,o]))),dead=new Set,sol=new Map;
 function go(left,avail,slots,path){if(!left){let a=path.slice().sort((x,y)=>x[0]-y[0]),key=a.map(([j,o])=>[j,o.r,o.s]).join(";");if(!sol.has(key))sol.set(key,a.map(([j,o])=>[bank[j].p,o.r,o.s]));return true}
 if(!slots||!avail)return false;let id=left+":"+avail+":"+slots;if(dead.has(id))return false;let cap=[];for(let j=0;j<opts.length;j++)if(avail>>j&1)cap.push(Math.max(0,...opts[j].map(o=>pc(left&o.z))));cap.sort((a,b)=>b-a);if(cap.slice(0,slots).reduce((a,b)=>a+b,0)<pc(left)){dead.add(id);return false}
 let best=null;for(let i=0;i<cells.length;i++)if(left>>BigInt(i)&1n){let cand=byCell[i].filter(([j])=>avail>>j&1);if(!best||cand.length<best.length)best=cand;if(!best.length)break}
 let ok=false;for(let [j,o]of best)if(go(left&~o.z,avail^(1<<j),slots-1,[...path,[j,o]]))ok=true;if(!ok)dead.add(id);return ok}
 go(full,(1<<opts.length)-1,c.S,[]);caseCounts.push(sol.size);
 for(let a of sol.values())sols.push(c.g.ps.map(([p,r])=>[p,r,0]).concat(c.path,a));
}
assert(caseCounts.filter(x=>x===288).length===24&&caseCounts.filter(x=>x===0).length===48&&sols.length===6912);
const index=new Map(B.map((g,i)=>[g.p,i])),units=Array.from({length:240},(_,i)=>i).filter(i=>i%2&&i%3&&i%5);
function mk(path){return path.map(([p,r,s])=>{let g=B[index.get(p)];return {p,d:g.r,r,t:g.r%2?null:(r+g.r/2)%g.r,s}}).sort((a,b)=>index.get(a.p)-index.get(b.p))}
function key(A,u=1){return A.map(g=>[g.p,(g.r*u)%g.d,g.s].join(":")).join(" ")}
let repr=new Map;
for(let path of sols){let A=mk(path),k=key(A);repr.set(k,A)}
assert(repr.size===6912&&new Set([...repr.values()].map(a=>a.map(g=>g.p).join(","))).size===1);
let orbits=new Set;for(let A of repr.values()){let canon=key(A);for(let u of units){let x=key(A,u);if(x<canon)canon=x}orbits.add(canon)}
assert(orbits.size===216);let reps=[...orbits].map(k=>repr.get(k));assert(reps.every(A=>units.filter(u=>A.every(g=>g.r*u%g.d===g.r)).length===2));
function score(A){let count=[Array(240).fill(0),Array(240).fill(0)],owner=[Array(240).fill(-1),Array(240).fill(-1)],loss=Array(A.length).fill(0);for(let i=0;i<A.length;i++){let g=A[i];for(let s=0;s<2;s++){let z=g.d%2?(s===g.s?g.r:null):s?g.t:g.r;if(z===null)continue;for(let e=z;e<240;e+=g.d){count[s][e]++;owner[s][e]=i}}}let P=0,S=0;for(let e=0;e<240;e++){assert(count[0][e]&&count[1][e]);if(count[0][e]>=2&&count[1][e]>=2)P++;for(let s=0;s<2;s++)if(count[s][e]===1)loss[owner[s][e]]++;else S++;}return {P,S,loss:Math.max(...loss),losses:loss,count,owner}}
let frontier=[],baseFront=[],histo={};
function push(F,x){if(F.some(y=>y.loss<=x.loss&&y.P>=x.P))return;for(let i=F.length-1;i>=0;i--)if(F[i].loss>=x.loss&&F[i].P<=x.P)F.splice(i,1);F.push(x)}
for(let i=0;i<reps.length;i++){let A=reps[i],s=score(A);histo[s.loss+":"+s.P]=(histo[s.loss+":"+s.P]||0)+1;push(baseFront,{i,P:s.P,loss:s.loss,S:s.S});
 for(let g of B.filter(g=>!A.some(q=>q.p===g.p)))for(let r=0;r<g.r;r++){let L=s.losses.slice(),P=s.P,S=s.S;
 for(let sign=0;sign<2;sign++)for(let e=(r+sign*g.r/2)%g.r;e<240;e+=g.r)if(s.count[sign][e]===1){L[s.owner[sign][e]]--;S++;if(s.count[1-sign][e]>=2)P++;}
 push(frontier,{i,p:g.p,r,P,loss:Math.max(...L),S})}}
const sig=a=>a.map(x=>x.loss+":"+x.P).sort().join(",");
assert(sig(baseFront)==="104:24,108:28"&&sig(frontier)==="101:26,102:27,105:30,108:31");
console.log(caseCounts,histo,baseFront,frontier);

```
