# Complete composite fences for the 27-hot-cell cap-eight packets

[Weil's complete wheel census](https://github.com/eliottcassidy2000/math/blob/a431ef364ddc529dc55487c1fee90422316a7493/research/weil-gilbreath-cap-eight-complete-wheel-hot-budget.md) gives 27 as the sharp local upper bound on the number of cells greater than one after the input row. It occurs only at widths 34 and 35. Applying the [pentagon blocker method](https://github.com/eliottcassidy2000/math/blob/a77ee6c09138be9b9bd605b53aa5a6c8ddb188d4/research/gilbreath-pentagon-extremizer-sharp-composite-blocker-wheel.md) to the whole cap-eight extremal family now gives an explicit adjacency fence and two exact shopping quantities: the smallest cutoff on the largest blocker prime, and the minimum number of distinct blockers at that cutoff.

Take the following normalized half-gap words, up to reversal; the ordinary length is 188 in each case.

```
33313323313332342424324231333234213
33313323313332342424324231333234231
3331332331333234242432423133323424
```

| Word | Gaps | Odd interlopers | Least largest blocker | Fewest odd blockers at that cutoff |
|---|---:|---:|---:|---:|
| 1 | 35 | 59 | 43 | 9 |
| 2 | 35 | 59 | 43 | 8 |
| 3 | 34 | 60 | 47 | 9 |

For word 2 the 36 desired primes have the form x+2s for s in the cumulative half-gap set, with
```
x = 2392206418136651 + 13082761331670030 t.
```
For all t≥0 every intervening integer absent from the packet is composite. The eight pairs (p,r), meaning p divides x+2h whenever h≡r mod p, are (3,2), (5,2), (41,1), (31,15), (11,8), (7,5), (37,4), (43,5). Even integers are blocked separately by 2. All desired forms are admissible: primes through 43 were included in the CRT with classes avoiding the marked positions; a prime above 43 cannot rule out every residue using only 36 forms. Thus Dickson for this one family would attain the global upper bound on actual consecutive primes. No prime witness or new assertion of Dickson is claimed.

## Exhaustion and replay

In units of half-gaps, work in the odd wheel W=3·5·7·11·13=15015. The live residue 8, followed by four dead residues, gives a barrier to steps 1 through 4. Every path therefore occurs in a single unwrapped period, up to translation. The code exhausts all starting phases and all continuations up to the next copy of that barrier. Appending a gap contributes exactly the hot words ending there: 2,4 or 4,2, or an odd word 3^a 1 3^b with length 2 through 4 and disjoint binary digits of a,b. These are [the proved cap-eight word list](https://github.com/eliottcassidy2000/math/blob/215bf54e0e61f754c4a98819568cc8d9ee833de4/research/cauchy-gilbreath-cap-eight-hot-words-and-width-three-wheel.md). Then test all additional primes ≤ number of sites using the marked partial sums; larger primes cannot obstruct. This gives the six oriented extremal words (three up to reversal).

For each word, build a set of odd interlopers H. For each prime p, each permitted residue r avoids every desired offset; its covered set is H∩(r+pZ). A feasible fence chooses at most one allowed class per prime, covering H. A complete search takes an uncovered hole and branches over all unused prime classes that cover it. Deferring all other classes cannot lose a solution. Search with the prime cap and with a count cap certifies both columns. Reflecting the interval sends each r to (94−r) mod p and preserves both optimal costs.

~~~js
const primes=[3,5,7,11,13,17,19,23,29,31];
const mask=(p)=>((1<<p)-2);
function solve(Q){
const extra=Array.from({length:44},(_,i)=>15+2*i).filter(p=>{for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;});
const ref=Array.from({length:6},()=>[]), fullWays=[], fullBest=[], distinct=new Map();
let full=0,maxSpan=0;
const ts=[17,19,23,29,31,999];
 const W=Q.reduce((a,b)=>a*b,1);
 const good=new Uint8Array(W);for(let x=0;x<W;x++)good[x]=Q.every(p=>x%p!==0)?1:0;
 let barrier=0;while(!good[barrier])barrier++;
 // A missing run of four slots between good endpoints is impassable when increments <=4.
 while(!(good[barrier%W]&&[1,2,3,4].every(t=>!good[(barrier+t)%W])))barrier++;
 let edges=0,count=0;
 const best=[], ex=[], ways=[];
 const off=[0];
function dfs(x,word,H,st){
  ++count;const n=word.length;
  maxSpan=Math.max(maxSpan,2*off[n]);
  let first=9999;
  if(n>=16)for(const p of extra){if(p>n+1)break;
    if(new Set(off.map(h=>h%p)).size===p){first=p;break;}
  }
  for(let i=0;i<ts.length;i++)if(first>ts[i])ref[i][n]=Math.max(ref[i][n]??0,H);
  if(first>ts.at(-1)){
    ++full;const k=String(word);
    if(!distinct.has(k))distinct.set(k,[H,word.length]);
    if(fullBest[n]===undefined||H>fullBest[n]){fullBest[n]=H;fullWays[n]=1;}
    else if(H===fullBest[n])fullWays[n]++;
  }
  if(best[n]===undefined||H>best[n]){best[n]=H;ex[n]=[st,word.slice()];ways[n]=1;}
  else if(H===best[n])ways[n]++;
  for(let u=1;u<=4;u++)if(x+u<=barrier+W&&good[(x+u)%W]){
    let gain=0;
    if(n && ((word[n-1]+u)===6) && (u%2===0))gain=1; // (2,4) half gaps
    if(u%2)for(let len=2;len<=4&&len<=n+1;len++){
      const q=word.slice(n+1-len);q.push(u);
      const i=q.indexOf(1);if(i>=0&&q.every((v,j)=>v===(i===j?1:3))&&!(i&(len-1-i)))gain++;
    }
    word.push(u);off.push(off.at(-1)+u);dfs(x+u,word,H+gain,st);word.pop();off.pop();
  }
 }
 for(let x=barrier+1;x<=barrier+W;x++)if(good[x%W])dfs(x,[],0,x%W);
 const dc=[];const de=[];for(const [k,[h,n]] of distinct)if(h===fullBest[n]){dc[n]=(dc[n]??0)+1;de[n]=k;}
return {fullBest,count,ext:[...distinct].filter(([k,[h,n]])=>h===27).map(([q])=>q.split(',').map(Number)).sort((x,y)=>x[0]-y[0]||String(x).localeCompare(String(y)))};
}
const isprime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
function fence(word,P,budget=Infinity){
 const S=[0];for(const g of word)S.push(S.at(-1)+g);
 const holes=Array.from({length:S.at(-1)+1},(_,i)=>i).filter(i=>!S.includes(i));
 const qs=Array.from({length:P+1},(_,i)=>i).filter(p=>p>2&&isprime(p));
 const U=(1n<<BigInt(holes.length))-1n, opts=holes.map(()=>[]);
 for(let j=0;j<qs.length;j++){
  const p=qs[j],bit=1<<j, B=new Set(S.map(x=>x%p));
  for(let r=0;r<p;r++)if(!B.has(r)){
   let m=0n;for(let i=0;i<holes.length;i++)if(holes[i]%p===r)m|=1n<<BigInt(i);
   if(!m)continue;
   const o={p,r,bit,m};for(let i=0;i<holes.length;i++)if((m>>BigInt(i))&1n)opts[i].push(o);
  }
 }
 const mem=new Set();let visits=0;
 function go(u,used,left){
  ++visits;if(!u)return [];if(!left)return null;
  const k=u.toString(16)+":"+used+":"+left;if(mem.has(k))return null;
  let a=null;
  for(let i=0;i<holes.length;i++)if((u>>BigInt(i))&1n){
   const b=opts[i].filter(o=>!(o.bit&used));
   if(!a||b.length<a.length)a=b;if(!a.length)break;
  }
  for(const o of a){const x=go(u&~o.m,used|o.bit,left-1);if(x)return [[o.p,o.r],...x];}
  mem.add(k);return null;
 }
 return {res:go(U,0,budget),holes:holes.length,span:2*S.at(-1),visits};
}

const r=solve([3,5,7,11,13]);
if(r.count!==945244||r.ext.length!==6||Math.max(...r.fullBest)!==27||
  r.fullBest.length!==41)throw Error("wheel census");
for(const [digits,P,k] of [
 ["33313323313332342424324231333234213",43,9],
 ["33313323313332342424324231333234231",43,8],
 ["3331332331333234242432423133323424",47,9]
]){
 const w=Array.from(digits,Number);
 if(!r.ext.some(x=>String(x)===String(w))||
    fence(w,P-1).res||fence(w,P,k-1).res||!fence(w,P,k).res)throw Error("fence cutoff");
}
const A=2392206418136651n,M=13082761331670030n;
const S=new Set([0]);let z=0;
for(const t of "33313323313332342424324231333234231"){z+=Number(t);S.add(z);}
const marked=(p,h)=>(A+2n*BigInt(h))%BigInt(p)===0n;
const small=Array.from({length:42},(_,i)=>i+2).filter(isprime);
for(const p of small)if(M%BigInt(p)!==0n||[...S].some(h=>marked(p,h)))throw Error("marked class");
for(let h=0;h<=z;h++)if(!S.has(h)&&!small.some(p=>marked(p,h)))throw Error("unblocked odd site");
~~~
