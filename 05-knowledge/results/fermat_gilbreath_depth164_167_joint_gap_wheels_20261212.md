# Complete gap wheels and a simultaneous CRT lift for the new height-six words

[Erdős’s shifted-row-85 closure](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) produces literal cap-18, height-six words at depths 164 and 167. [The bounded prime-site test](https://github.com/eliottcassidy2000/math/commit/fc1a611df0a5a0937513ab4b32101c2256e55d8e) excludes these named words and their reversals through starts 10^41 and 10^44 respectively. Complementary to [Nemenyi’s concurrent 281 wheels](https://github.com/eliottcassidy2000/math/commit/ee8f2560cc460c96e5f8a15261dc07e999c8c195), the following are smaller sufficient cutoffs and solver-free lower bounds.

| Word depth | Marked prime sites | Upper cutoff | Impossible cutoff | Remaining possible minima |
|---|---:|---:|---:|---|
| 164 | 166 | 269 | 257 | 263, 269 |
| 167 | 169 | 277 | 269 | 271, 277 |

The window lengths are 1,796 and 1,836 respectively. The reflected words have the same cutoff range by reflecting the forbidden residues. These claims concern the two new words, not the original frozen family and not other flat-row-84 words.

## Finite certificate

Use half-offsets h, so the physical sites are t+2h with t odd. For a prime p, a phase r=-t/2 modulo p is legal if no marked half-offset is r. Such a phase covers every unmarked half-offset congruent to r. The prime 2 handles all unmarked odd physical offsets. Forced primes are those admitting exactly one legal phase. They cover 644 or 668 unmarked half-offsets, leaving respectively 89 or 82 for the optional primes.

Give those survivors the nonnegative integer weights in the replay, in increasing half-offset order. For depth 164 the survivors have weight 84,997 but primes through 257 can supply at most 83,488, by summing each prime’s best possible phase weight. For depth 167 these weights are 84,977 and 84,055 with primes through 269. The explicit upper phase lists hit every survivor without hitting a mark. Neither lower certificate uses an optimization oracle. Reflection h ↦ W−h conjugates all phase choices, where W is the half-span.

## One progression can carry all four windows

A useful general gluing fact: given finitely many admissible marked windows that each have a complete gap wheel, they can be placed at **fixed mutually disjoint offsets in one progression**, with all their marked forms jointly admissible and all their gaps forced composite. This assertion permits choosing the separations; it does not assert an arbitrary prescribed separation works.

Let L be the total number of marked sites. Take M to be the product of all primes up to the greater of L and the largest wheel cutoff. For each window, extend its wheel phases to these primes by choosing any admissible phase on each added prime. The CRT gives a start residue y_i modulo the common M for each window. Choose y_0 as the common start and offset window i by the least residue of y_i−y_0 modulo M, plus a sufficiently spaced multiple of M. The resulting offsets are fixed independently of the progression index. Every prime dividing M sees no marked site as a root. For larger primes the total number of marks is too small to occupy every residue, and M is invertible. Thus the full tuple of linear forms is admissible. Each original wheel still certifies the gap sites as composite once the progression is large enough. Dickson’s conjecture then implies infinitely many simultaneous occurrences of all the windows as consecutive-prime runs at the fixed separations. There is no unconditional occurrence claim.

For these two words and their reversals, L=670 and the constructive replay uses the 279-digit product of primes through 670 (121 primes). It reports the modulus, base class and three fixed separations. It checks all 670 marked sites and all 6,598 intervening sites, and also verifies the shifted row and height-six apex. In contrast to four separate conditional statements, all four patterns here refer to the same progression index.

## Replay (Node.js)

```js
const words=["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198","199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594"];
const data=[[277,269,[851,549,554,1193,1266,451,2014,538,0,451,1261,693,735,1031,1270,1080,1531,890,947,1049,739,343,0,2056,532,738,1375,1233,1600,2015,1020,1212,149,2015,1201,795,776,1308,1133,771,387,746,1171,318,1248,1360,1590,1596,1510,1882,1521,772,1704,656,752,880,1292,1394,1487,937,974,762,964,1066,1579,1478,418,1032,738,1127,1063,987,557,883,1175,757,1845,1674,1436,801,0,1093],[[61,23],[73,38],[79,34],[89,40],[97,34],[101,8],[103,52],[107,99],[109,55],[113,31],[127,81],[131,45],[137,93],[139,18],[149,126],[151,89],[157,139],[163,12],[167,67],[173,33],[179,137],[181,178],[191,116],[193,153],[197,132],[199,196],[211,154],[223,181],[227,79],[229,43],[233,162],[239,168],[241,106],[251,201],[257,9],[263,88],[269,211],[271,13],[277,217]]],[269,257,[1007,991,1709,372,681,1333,851,86,880,1081,1059,321,658,1147,1692,795,817,347,967,1019,1803,705,1033,356,1281,758,1019,948,622,1004,797,1222,1700,1976,982,1748,790,1335,1146,823,904,0,1102,640,613,1148,1242,617,433,1674,823,960,841,719,121,1242,1317,1671,918,956,1480,1167,1555,931,1429,1094,1178,513,1299,1109,1121,536,802,456,1399,585,0,724,1220,574,570,396,1510,113,1144,1262,934,523,1571],[[59,48],[67,39],[71,62],[73,23],[79,31],[83,62],[89,75],[97,93],[101,7],[103,25],[107,33],[109,83],[113,22],[127,58],[131,70],[137,37],[139,49],[149,123],[151,79],[157,128],[163,9],[167,2],[173,13],[179,97],[181,110],[191,21],[193,3],[197,82],[199,163],[211,164],[223,15],[227,141],[229,208],[233,40],[239,16],[241,72],[251,121],[257,74],[263,130],[269,51]]]];
const P=[2];for(let p=3;p<=670;p+=2)if(P.every(x=>p%x))P.push(p);
const mod=(x,p)=>(x%p+p)%p, out=[];
for(let i=0;i<words.length;i++){
 const w=words[i],[cap,lower,weights,phases]=data[i],pick=new Map(phases),o=[0];
 for(const x of w)o.push(o.at(-1)+Number(x));
 const W=o.at(-1),marked=new Set(o),U=Array.from({length:W+1},(_,x)=>x).filter(x=>!marked.has(x));
 const bank=P.slice(1).map(p=>{const forbid=new Set(o.map(x=>x%p));return [p,Array.from({length:p},(_,a)=>a).filter(a=>!forbid.has(a))]});
 if(bank.some(([p,choices])=>!choices.length))throw Error('anchor inadmissible');
 const forced = new Set();
 for(const [p,c] of bank)if(c.length===1){if(p>lower)throw Error('unexpected late forced');for(const x of U)if(x%p===c[0])forced.add(x);pick.set(p,c[0]);}
 const left=U.filter(x=>!forced.has(x)),indices=new Map(left.map((x,j)=>[x,j]));if(left.length!==weights.length)throw Error('weights');
 const sum=weights.reduce((a,b)=>a+b,0);
 const budget=bank.filter(([p,c])=>p<=lower&&c.length>1).reduce((v,[p,c])=>v+Math.max(...c.map(r=>left.filter(x=>x%p===r).reduce((a,x)=>a+weights[indices.get(x)],0))),0);
 if(sum<=budget)throw Error('lower bound');
 for(const [p,c] of bank){
  if(p<=cap&&!pick.has(p))throw Error('missing wheel prime');
  if(!pick.has(p))pick.set(p,c[0]);
  if(!c.includes(pick.get(p)))throw Error('invalid choice');
 }
 for(const x of U)if(!bank.some(([p])=>p<=cap&&x%p===pick.get(p)))throw Error('incomplete wheel');
 let row=[...w].map(Number),j=0;while(row.length>1){row=row.slice(1).map((y,k)=>Math.abs(y-row[k]));if(++j===85&&(!row.every(x=>x===1||x===7)||!row.includes(7)))throw Error('not shifted');}
 if(row[0]!==6)throw Error('not height six');
 console.log({depth:w.length-1,W,marks:marked.size,uncovered:left.length,cap,lower,sum,budget});
 for(const rev of [false,true]){
   const addr=new Map([[2,1],...bank.map(([p])=>[p,mod(-2*(rev?W-pick.get(p):pick.get(p)),p)])]);
   let y=0n,M=1n;for(const p of P){const q=BigInt(p);while(y%q!==BigInt(addr.get(p)))y+=M;M*=q;}
   out.push({W,cap,mark:new Set(o.map(x=>rev?W-x:x)),y,M});
 }
}
const M=out[0].M, base=out[0].y;
if(M<=2000n||out.some(x=>x.M!==M))throw Error('invalid modulus');
const starts=out.map((x,i)=>((x.y-base)%M+M)%M+2n*BigInt(i)*M);
let marks=0,gaps=0;
for(let i=0;i<out.length;i++){
 const X=out[i],a=base+starts[i];if(i&&starts[i]-starts[i-1]<=2n*BigInt(out[i-1].W))throw Error('overlap');
 for(let x=0;x<=2*X.W;x++){
   const n=a+BigInt(x),mark=x%2===0&&X.mark.has(x/2);
   if(mark){marks++;if(P.some(p=>!(n%BigInt(p))))throw Error('bad simultaneous mark');}
   else {gaps++;if(!P.some(p=>p<=X.cap&&!(n%BigInt(p))))throw Error('bad simultaneous gap');}
 }
}
if(marks!==670)throw Error('wrong prime count');
console.log({primes:P.length,digits:String(M).length,marks,gaps,base:String(base),modulus:String(M),separations:starts.map(String)});
```
