# Global period-240 nineteen-guard erasure frontier

2026-12-20, Shannon. This settles Parmenides's requested extension of the [one-addition frontier](https://github.com/eliottcassidy2000/math/blob/a87b87d60c04ff59e274fa9f69dea70c25866836/research/shannon-brier240-all-eighteen-guard-phase-orbits-and-erasure.md) to every feasible 19-guard cover at period 240, with no old phase fixed.

**The exact global frontier is (101,26), (102,27), (105,30), (108,31)**, where the first coordinate is worst number of signed cells lost after deletion of one prime (smaller better), and the second is number of exponents whose two signs both survive every single prime deletion (larger better). No 19-guard cover has loss at most 105 and protection at least 31.

The proof splits into covers that contain an 18-guard cover and all others. The first family was exhaustively scored previously (216 affine orbits, all unused prime/phase choices). The second requires a genuinely free-phase search, not merely adding one guard to an existing solution.

## Exact reduction and enumeration

Rerun the global cover-capacity reduction at budget 19. The pure phase layouts passing are still 660, giving the same 19 affine/sign classes. After fixing the four large mixed primes, 252 normalized coarse states survive. Quotient each by unit multipliers preserving the pure phases (all transformations preserve the actual future phase banks); 34 coarse representatives remain. Exactly three have any completion at budget 19, with the same pure phases all zero and large mixed minus phases
```
7:0, 11:5, 31:1, 331:7
7:0, 11:5, 31:1, 331:13
7:0, 11:5, 31:1, 331:19
```
All three odd-order large guards listed here are assigned to their indicated minus sign. (Only 7 and 31 in this list have odd order.) Every other coarse representative has no completion.

Use a disjoint recursive cover search. Choose a missing signed cell whose available guard-phase candidates are fewest. Order these candidates. In branch j select candidate j, and permanently forbid all earlier candidates at this node from later choices in the branch. After returning from the branch, forbid its chosen candidate for later siblings, and restore all forbidden choices when leaving the node. Every full assignment has a unique first candidate covering the selected cell; that proves exhaustiveness and avoids duplicate selection orders. Empty phase masks may be ignored: they cannot belong to an irredundant cover of the residual board.

Each of the three coarse representatives produces exactly 3456 leaves with budget 19 exhausted, and 288 leaves which finish with 18 guards. This latter leaf type is already covered by the one-addition classification. Any irredundant 19-guard completion must be among the 3456 leaves: it cannot finish early. The exhausted leaves may also include some redundant cases; that does no harm. The Pareto frontier of their scores is just (104,26),(108,30), both dominated by the previously constructed one-addition frontier.

The complete conclusion is therefore exact at budget 19 for this prime inventory, not a statement about any other period. In particular, changing all phases cannot improve both the protection-31 and loss-105 threshold simultaneously.

## Replay

The previous 18-guard replay gives the first family. The following standalone replay regenerates the 34 states and scores all exhausted leaves for the second family. It uses the same prime factorization and upper-cover certificate as the global-18 theorem.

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
 if(caps.slice(0,19-ps.length).reduce((a,b)=>a+b,0)>=15*pc32(left))good.push({U:U>>>0,ps});return}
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
 large(0,Array(15).fill(~g.U),19-g.ps.length,false);assert(cnt===2325);
}
assert(res.length===252);
const units=Array.from({length:240},(_,i)=>i).filter(i=>i%2&&i%3&&i%5),classes=new Map;
for(let c of res){let ps=JSON.stringify(c.g.ps),U=units.filter(u=>c.g.ps.every(([p,r])=>r*u%B.find(g=>g.p===p).r===r));let key=c.path.map(([p,r,s])=>p+":"+r+":"+s).join(";"),min=key;for(let u of U){let k=c.path.map(([p,r,s])=>p+":"+r*u%B.find(g=>g.p===p).r+":"+s).join(";");if(k<min)min=k}let k=ps+"|"+min;if(!classes.has(k))classes.set(k,c)}
assert(classes.size===34);
const bank=remain.map(i=>mix[i]);
function pc(x){let c=0;while(x){x&=x-1n;c++}return c}
function score(A){let c=[new Uint8Array(240),new Uint8Array(240)],own=[new Uint8Array(240),new Uint8Array(240)],loss=Array(A.length).fill(0),P=0,S=0;for(let i=0;i<A.length;i++){let g=A[i];for(let s=0;s<2;s++){let r=g.d%2?s===g.s?g.r:null:s?(g.r+g.d/2)%g.d:g.r;if(r===null)continue;for(let e=r;e<240;e+=g.d){c[s][e]++;own[s][e]=i}}}for(let e=0;e<240;e++){assert(c[0][e]&&c[1][e]);if(c[0][e]>=2&&c[1][e]>=2)P++;for(let s=0;s<2;s++)if(c[s][e]===1)loss[own[s][e]]++;else S++}return {P,S,loss:Math.max(...loss)}}
let census=[],front=[];
function push(x){if(!front.some(y=>y.P>=x.P&&y.loss<=x.loss)){front=front.filter(y=>!(y.P<=x.P&&y.loss>=x.loss));front.push(x)}}
for(let c of classes.values()){
 let cells=[];for(let s=0;s<2;s++)for(let e=0;e<240;e++)if(c.L[e%15]>>>(e%16+16*s)&1)cells.push({s,e});
 let full=(1n<<BigInt(cells.length))-1n;
 let opts=bank.map(g=>{let a=[];for(let s=0;s<(g.r%2?2:1);s++)for(let r=0;r<g.r;r++){let z=0n;for(let i=0;i<cells.length;i++){let x=cells[i];if(g.r%2?x.s===s&&x.e%g.r===r:x.e%g.r===(r+x.s*g.r/2)%g.r)z|=1n<<BigInt(i)}if(z)a.push({z,r,s})}return a});
 let byCell=cells.map((_,i)=>opts.flatMap((ls,j)=>ls.map((o,k)=>[j,k,o]).filter(([j,k,o])=>o.z>>BigInt(i)&1n))),allowed=opts.map(a=>new Uint8Array(a.length).fill(1));let calls=0,sol=0,short=0;
 function go(left,avail,slots,path){calls++;if(!left){if(slots>0){short++;return}sol++;
 let a=c.g.ps.map(([p,r])=>[p,r,0]).concat(c.path,path).map(([p,r,s])=>({p,d:B.find(g=>g.p===p).r,r,s}));push(score(a));return}
 if(!slots||!avail)return;
 let cap=[];for(let j=0;j<opts.length;j++)if(avail>>j&1){let m=0;for(let k=0;k<opts[j].length;k++)if(allowed[j][k])m=Math.max(m,pc(left&opts[j][k].z));cap.push(m)}cap.sort((a,b)=>b-a);if(cap.slice(0,slots).reduce((a,b)=>a+b,0)<pc(left))return;
 let best=null;for(let i=0;i<cells.length;i++)if(left>>BigInt(i)&1n){let cand=byCell[i].filter(([j,k])=>(avail>>j&1)&&allowed[j][k]);if(!best||cand.length<best.length)best=cand;if(best.length===0)break}
 let restored=[];for(let [j,k,o]of best){if(!allowed[j][k])continue;go(left&~o.z,avail^(1<<j),slots-1,[...path,[bank[j].p,o.r,o.s]]);allowed[j][k]=0;restored.push([j,k])}for(let [j,k]of restored)allowed[j][k]=1
 }
 go(full,(1<<opts.length)-1,c.S,[]);census.push({ps:c.g.ps,path:c.path,calls,sol,short});
}
assert(census.filter(x=>x.sol===3456&&x.short===288).length===3&&census.filter(x=>!x.sol&&!x.short).length===31);
assert(front.map(x=>x.loss+":"+x.P).sort().join(",")==="104:26,108:30");
console.log(census,front);

```
