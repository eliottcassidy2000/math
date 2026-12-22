# Exact 137-cell extremizer: changing six small-prime phases saves one fresh guard and 221x CRT product

The [exact cap-eleven extremum of 137](https://github.com/eliottcassidy2000/math/commit/ac3b9efade4bd39c3663145c45dddeac9dc9b134) is a tape of 141 marks in half-span 913. This note compares its original declared small-prime phases with one explicit alternative. Both leave exactly 56 unmarked holes, but their guardability differs. These are **exact optima conditional on the specified small-prime phase choice**, not an exhaustive global search over all small-prime phases, nor a claim of prime occurrence.

| small phases | residual | min fresh count | min cap at min count | min product at cap | min sum at cap |
|---|---:|---:|---:|---:|---:|
| original | 56 | 27 | 547 | 138414334625303206990365538822553148366175310805633929267969072059 | 7557 |
| alternative | 56 | 26 | 523 | 626273927368684846076294393485856293136479371065200333017739777 | 7254 |

The alternative's product is 221.0124493 times smaller, and its product-minimum and sum-minimum banks differ (sum of product-optimal bank 7262, minimum sum 7254). It was found by varying safe small-prime phases with a seeded coordinate search and then testing the exact packet gain; the displayed certificate does not depend on that heuristic. Six changed small phases are 59:58->37, 67:3->36, 71:65->55, 107:92->21, 131:7->65, 139:37->117.

## Optimal counts
For any prime >139, enumerate safe residue classes on residual half-offsets; primes >913 can cover at most one. Original phases give 173 exact pairs and four exact triples:
```
[151,96,[247,549,700]]
[163,60,[60,549,712]]
[211,21,[232,654,865]]
[229,60,[60,289,747]]
```
The largest disjoint rainbow triple family has size three. Thus 26 guards cover at most 55 slots, and 27 require either 2 triples+25 pairs or 3 triples+23 pairs+1 singleton.

The alternative gives six exact triples:
```
[149,50,[199,348,795]]
[151,96,[247,549,700]]
[163,60,[60,549,712]]
[211,21,[232,654,865]]
[229,60,[60,289,747]]
[263,4,[4,267,793]]
```
At most five are disjoint; the 163 triple overlaps the 151 and 229 triples. Therefore 25 guards cover at most 55 slots, and 26 require either 4 triples+22 pairs or 5 triples+20 pairs+1 singleton. These bounds apply to arbitrary overlapping covers: assign each hole to a single selected guard and allow any pair subset of a safe triple, and any singleton subset of a safe class.

Exact MRV search enumerates all compatible triple starts, then branches on an uncovered slot with fewest available pairs/singletons. Memoize uncovered slots, used prime mask, and singleton quota, retaining the best cumulative objective. Original cap 541 fails (144,824 calls, five starts); cap 547 succeeds, product/sum optimization 211,793/211,185 calls. Alternative cap 521 fails (461 calls, seven starts); cap 523 succeeds (25,115/25,000 calls). Each lower cap is the preceding prime. The number of calls is deterministic for the supplied ordering.

## Certificates
Original phases given by Euclid:
```
[[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,58],[61,58],[67,3],[71,65],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,92],[109,65],[113,25],[127,22],[131,7],[137,20],[139,37]]
```
Original product-minimum bank:
```
[151,96,[247,549,700]]
[211,21,[232,654,865]]
[431,103,[103,534]]
[491,274,[274,765]]
[547,93,[93,640]]
[263,4,[4,267]]
[233,94,[94,327]]
[487,390,[390,877]]
[271,77,[348,619]]
[433,402,[402,835]]
[181,173,[535,897]]
[149,57,[355,802]]
[179,35,[214,393]]
[241,23,[264,505]]
[251,39,[39,792]]
[229,95,[324,553]]
[157,9,[480,637]]
[401,289,[289,690]]
[313,169,[169,795]]
[239,119,[358,597]]
[227,41,[268,495]]
[191,184,[184,375]]
[193,60,[60,639]]
[199,115,[513,712]]
[443,220,[220,663]]
[283,49,[49,898]]
[163,95,[747,910]]
```
Alternative phases:
```
[[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,37],[61,58],[67,36],[71,55],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,21],[109,65],[113,25],[127,22],[131,65],[137,20],[139,117]]
```
Alternative product-minimum bank:
```
[149,50,[199,348,795]]
[151,96,[247,549,700]]
[211,21,[232,654,865]]
[263,4,[4,267,793]]
[293,220,[220,513]]
[229,161,[390,619]]
[433,402,[402,835]]
[379,93,[93,472]]
[359,274,[274,633]]
[193,7,[7,393]]
[523,39,[39,562]]
[163,60,[60,712]]
[313,284,[597,910]]
[239,85,[324,802]]
[179,16,[553,732]]
[191,184,[184,375]]
[401,289,[289,690]]
[223,49,[49,495]]
[227,66,[520,747]]
[449,358,[358,807]]
[257,126,[640,897]]
[181,174,[355,898]]
[271,264,[264,535]]
[157,9,[480,637]]
[479,169,[169,648]]
[349,94,[94,792]]
```
Alternative sum-minimum bank:
```
[149,50,[199,348,795]]
[151,96,[247,549,700]]
[211,21,[232,654,865]]
[263,4,[4,267,793]]
[293,220,[220,513]]
[229,161,[390,619]]
[433,402,[402,835]]
[379,93,[93,472]]
[359,274,[274,633]]
[193,7,[7,393]]
[523,39,[39,562]]
[419,60,[60,898]]
[271,84,[355,897]]
[311,184,[184,495]]
[313,11,[324,637]]
[163,95,[747,910]]
[157,49,[49,520]]
[191,98,[289,480]]
[167,139,[640,807]]
[269,264,[264,802]]
[239,119,[358,597]]
[179,16,[553,732]]
[257,21,[535,792]]
[521,169,[169,690]]
[277,94,[94,648]]
[337,38,[375,712]]
```
Every packet lies in a safe residue class on its prime; the packets partition the corresponding residual, with distinct primes. CRT chooses odd A and A≡-2q mod p for every listed small or fresh phase. Dickson applied to the 141 marked forms would then give infinitely many consecutive-prime copies, because every unmarked odd position is guarded by a prime for sufficiently large A. This remains conditional.

## Reproduction JS
Run the following twice, t0=2 for original phases and t0=4 for alternative phases. The solver's two cases reflect the required disjoint packet sizes (including a possible single slot). This is the actual exact solver, not a floating-point integer-program output.
```js
const g=[10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10];
const off=g.reduce((a,x)=>(a.push(a.at(-1)+x),a),[0]);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const pr=Array.from({length:914},(_,i)=>i).filter(p=>p>139&&prime(p));
function replay(fixed,t0,lower,upper){
 for(let [p,q] of fixed)if(off.some(x=>x%p===q))throw Error("unsafe small phase");
 const rem=Array.from({length:914},(_,i)=>i).filter(x=>!off.includes(x)&&!fixed.some(([p,q])=>x%p===q));
 if(rem.length!==56)throw Error("residual");
 const C=[];for(let p of pr){let bad=new Set(off.map(x=>x%p)),mp=new Map;
 for(let x of rem){let q=x%p;if(bad.has(q))continue;let l=mp.get(q)||[];l.push(x);mp.set(q,l)}
 for(let [q,l] of mp)C.push({p,q,l})}
 function solve137(cap,mode="first",t0=2){let Cs=C.filter(c=>c.p<=cap),bit=i=>1n<<BigInt(i),pb=p=>bit(pr.indexOf(p)),full=(1n<<BigInt(rem.length))-1n;let arr=Array.from({length:rem.length},()=>({pair:[],single:[]})),T=Cs.filter(c=>c.l.length===3).map(c=>({...c,m:c.l.reduce((v,x)=>v|bit(rem.indexOf(x)),0n),b:pb(c.p)}));for(let c of Cs){let b=pb(c.p);for(let x of c.l)arr[rem.indexOf(x)].single.push({p:c.p,q:c.q,l:[x],m:bit(rem.indexOf(x)),b});for(let i=0;i<c.l.length;i++)for(let j=i+1;j<c.l.length;j++){let a=rem.indexOf(c.l[i]),d=rem.indexOf(c.l[j]),o={p:c.p,q:c.q,l:[c.l[i],c.l[j]],m:bit(a)|bit(d),b};arr[a].pair.push(o);arr[d].pair.push(o)}}let best=null,sol=null,nodes=0,starts=0,memo=new Map;function dfs(m,u,s,bank,cost){nodes++;if(!m){if(!s&&(best===null||cost<best)){best=cost;sol=bank.slice()}return mode==="first"&&!s}if(best!==null&&cost>=best)return false;let key=m.toString(36)+"|"+u.toString(36)+"|"+s;if(memo.has(key)&&memo.get(key)<=cost)return false;memo.set(key,cost);let opts=null;for(let i=0;i<rem.length;i++)if(m&bit(i)){let p=arr[i].pair.filter(x=>(x.m&m)===x.m&&!(x.b&u));if(s)p=p.concat(arr[i].single.filter(x=>!(x.b&u)));if(!p.length)return false;if(!opts||p.length<opts.length){opts=p;if(opts.length===1)break}}for(let x of opts)if(dfs(m^x.m,u|x.b,s-(x.l.length===1?1:0),bank.concat(x),mode==="sum"?cost+BigInt(x.p):cost*BigInt(x.p)))return true;return false}function comb(k,j,m,u,bank,s){if(!k){starts++;return dfs(m,u,s,bank,bank.reduce((z,c)=>mode==="sum"?z+BigInt(c.p):z*BigInt(c.p),mode==="sum"?0n:1n))}for(let i=j;i<T.length;i++){let x=T[i];if((m&x.m)!==x.m||u&x.b)continue;if(comb(k-1,i+1,m^x.m,u|x.b,bank.concat(x),s))return true}return false}if(!comb(t0,0,full,0n,[],0))comb(t0+1,0,full,0n,[],1);return{cap,nodes,starts,best:best?.toString(),sol:sol?.map(({p,q,l})=>({p,q,l})),found:!!sol}}
 const a=solve137(lower,"product",t0),b=solve137(upper,"product",t0),s=solve137(upper,"sum",t0);
 if(a.found||!b.found||!s.found)throw Error("frontier");
 console.log(a,b,s);
}
replay([[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,58],[61,58],[67,3],[71,65],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,92],[109,65],[113,25],[127,22],[131,7],[137,20],[139,37]],2,541,547);
replay([[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,37],[61,58],[67,36],[71,55],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,21],[109,65],[113,25],[127,22],[131,65],[137,20],[139,117]],4,521,523);
```

Archive splices: [June prime-gear clocks and covering-system bridge](https://github.com/eliottcassidy2000/math/commit/b013008e7ec95d73850fb2a1553035eb1317ea88) distinguishes which primes really constrain the covering; [July correction to lcm-chain capacity](https://github.com/eliottcassidy2000/math/commit/94487d99a42a65da5afd7b7b6ec0f82c8105d2dc) separates CRT group freedom from the numerical scale of a prime; [named repeated-prime rainbow localization](https://github.com/eliottcassidy2000/math/commit/cb977496f93619d5654fe15b69d90f1d28acda27) keeps the prime label even when two identical size packets look interchangeable. The key result here is that the number of residual holes is exactly the same in both phases, yet joint disjoint-packet capacity and arithmetic height both improve.
