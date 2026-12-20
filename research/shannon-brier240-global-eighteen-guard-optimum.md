# Period 240: globally sharp eighteen-prime Brier cover

2026-12-20, Shannon. Scope: covers of both k*2^e−1 and k*2^e+1 with distinct prime guards whose multiplicative orders divide 240. The phase of every old and new guard is free. This strengthens the fixed-base 19 lower bound and the one-mobile-phase 18 upper/lower bounds of Hadamard, Euler, Lagrange and Gauss. It is not a claim about the least Brier number or other periods.

**Theorem.** The minimum is exactly 18, allowing arbitrary phase choices for every prime in the complete inventory.

## Upper certificate

|Prime|Order|Minus phase|Plus phase|Exclusive signed cells|
|---:|---:|---:|---:|---:|
|3|2|0|1|104|
|5|4|0|2|44|
|17|8|0|4|22|
|257|16|0|8|8|
|7|3|0|—|18|
|11|10|5|0|12|
|31|5|1|—|12|
|331|30|7|22|8|
|151|15|13|—|6|
|13|12|5|11|12|
|41|20|19|9|8|
|61681|40|23|3|2|
|61|60|47|17|4|
|1321|60|49|19|4|
|4562284561|120|83|23|2|
|241|24|4|16|3|
|97|48|8|32|4|
|673|48|24|0|4|

CRT gives
```
k = 1534374455458942874364273524699263687560781
M = 2973432870367815856860212156860722902606370
```
All residues k modulo M are odd; the least positive representative exceeds every guard. The rows cover every one of the 480 signed cells. Notice that the three long-order guards 4278255361,394783681,46908728641 are absent. All 18 used guards have an exclusive phase.

## Exhaustive lower certificate

The full inventory is the prime factorization of 2^240−1:
3² × 7 × 5² × 31 × 17 × 11 × 13 × 151 × 41 × 241 × 331 × 61681 × 61 × 1321 × 4562284561 × 257 × 97 × 673 × 4278255361 × 394783681 × 46908728641.
The order of each is in the replay below. A guard of even order d chooses its minus phase r and necessarily its plus phase r+d/2. A guard of odd order chooses exactly one sign and one phase. A guard may be omitted. These are all possibilities.

Use CRT coordinates modulo 16 and 15, with two signs. The pure dyadic guards (orders 2,4,8,16) affect whole odd-axis columns. Normalize the order-2 guard's phase to zero if present, by translation. For every pure subset and phase assignment, bound each remaining guard by its maximum number of still-uncovered signed cells; add only the largest allowed number of capacities. With a deliberately relaxed budget of 18, this passes just **660 of 1530** pure layouts. Quotient by the dyadic affine group x→ax+b, a odd, and independent global sign swap; these leave all mixed-guard phase banks invariant. Equal pure unions with equal cost are also interchangeable for the remaining problem. Exactly **19** representatives remain.

Next choose the phases (or absence) of orders 3,10,5,30 (primes 7,11,31,331). Odd-axis translation sets the phase modulo 3 of 7 to zero if present; independently sets the phase modulo 5 of 11 to zero if present, otherwise that of 31 if present. These choices do not change the dyadic coordinates. For each pure representative there are 2325 assignments after these normalizations. Apply the same capacity inequality, still relaxing to 18. In total 72 residual states survive, in exactly three pure layouts, 24 each.

|Pure phases (prime:phase)|survivors|max capacity surplus|
|---|---:|---:|
|3:0, 17:0, 257:0|0|-24|
|3:0, 17:0, 257:2|0|-28|
|3:0, 5:0|0|-12|
|3:0, 5:0, 257:0|0|-9|
|3:0, 5:0, 257:1|0|-9|
|3:0, 5:0, 257:2|0|-13|
|3:0, 5:0, 17:0|24|1|
|3:0, 5:0, 17:0, 257:0|24|6|
|3:0, 5:0, 17:0, 257:1|24|3|
|3:0, 5:0, 17:0, 257:2|0|-1|
|3:0, 5:0, 17:1|0|-5|
|3:0, 5:0, 17:1, 257:0|0|-2|
|3:0, 5:0, 17:1, 257:1|0|-7|
|3:0, 5:0, 17:1, 257:3|0|-3|
|3:0, 5:0, 17:1, 257:5|0|-1|
|3:0, 5:0, 17:1, 257:7|0|-3|
|3:0, 5:0, 17:2, 257:0|0|-11|
|3:0, 5:0, 17:2, 257:1|0|-11|
|3:0, 5:0, 17:2, 257:2|0|-15|

Finally test every survivor with the **actual budget 17**. Pick a missing cell having the fewest possible remaining guard/phase choices, and branch on selecting any such phase. Delete that guard from the available bank, decrement the budget, and apply the capacity upper bound again. A phase mask contained in another option of the same guard may be discarded; it can only cover less. The recursion fails in all 72 states: 67,970 recursive calls with the specified branch order. Thus 17 is impossible even when all phases are mobile.

## Standalone JavaScript replay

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
 function large(j,L,S,norm5){if(j===4){cnt++;let need=L.reduce((a,b)=>a+pc32(b),0);
 let cap=remain.map(k=>Math.max(...O[k].map(o=>o.c.reduce((a,l)=>a+pc32(L[l]&o.road),0)))).sort((a,b)=>b-a).slice(0,S).reduce((a,b)=>a+b,0);
 if(cap>=need)res.push({L,S});return}
 let k=fix[j];large(j+1,L,S,norm5);if(!S)return;
 for(let o of O[k]){if(j===0&&o.r!==0)continue;if(j===1&&o.r%5!==0)continue;if(j===2&&!norm5&&o.r!==0)continue;
 let T=L.slice();for(let l of o.c)T[l]&=~o.road;large(j+1,T,S-1,norm5||j===1||j===2)}
 }
 large(0,Array(15).fill(~g.U),18-g.ps.length,false);assert(cnt===2325);
}
assert(res.length===72);
function pc(x){let c=0;while(x){x&=x-1n;c++}return c}
let calls=0,bank=remain.map(i=>mix[i]);
for(let c of res){
 let cells=[];for(let s=0;s<2;s++)for(let e=0;e<240;e++)if(c.L[e%15]>>>(e%16+16*s)&1)cells.push({s,e});
 let full=(1n<<BigInt(cells.length))-1n;
 let opts=bank.map(g=>{let m=new Set;for(let s=0;s<(g.r%2?2:1);s++)for(let r=0;r<g.r;r++){let z=0n;for(let i=0;i<cells.length;i++){let x=cells[i];if(g.r%2?x.s===s&&x.e%g.r===r:x.e%g.r===(r+x.s*g.r/2)%g.r)z|=1n<<BigInt(i)}if(z)m.add(z)}return [...m].filter(o=>![...m].some(q=>q!==o&&(q&o)===o))});
 let byCell=cells.map((_,i)=>opts.flatMap((ls,j)=>ls.filter(o=>o>>BigInt(i)&1n).map(o=>[j,o])));
 let seen=new Set;
 function go(left,avail,slots){calls++;if(!left)return true;if(!slots||!avail)return false;
 let id=left+":"+avail+":"+slots;if(seen.has(id))return false;
 let cap=[];for(let j=0;j<opts.length;j++)if(avail>>j&1)cap.push(Math.max(0,...opts[j].map(o=>pc(left&o))));
 cap.sort((a,b)=>b-a);if(cap.slice(0,slots).reduce((a,b)=>a+b,0)<pc(left)){seen.add(id);return false}
 let best=null;for(let i=0;i<cells.length;i++)if(left>>BigInt(i)&1n){let cand=byCell[i].filter(([j])=>avail>>j&1);if(!best||cand.length<best.length)best=cand;if(!best.length)break}
 for(let [j,o]of best)if(go(left&~o,avail^(1<<j),slots-1))return true;
 seen.add(id);return false}
 assert(!go(full,(1<<opts.length)-1,c.S-1));
}
assert(calls===67970);
console.log("18 is sharp over the full period-240 bank", calls);
```

The key change from the named-base repair is to let old phases move *without restriction*. The coarse dyadic chart quotient carries the number of guards as well as the actual remaining cell mask; the odd-axis normalizations are independent CRT translations. This is an example of quotienting only by actual symmetries of the future option bank, rather than by a scalar defect count. It is not a general arithmetic descent theorem.
