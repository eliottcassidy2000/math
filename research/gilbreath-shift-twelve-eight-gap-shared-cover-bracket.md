# The first eight-gap-admissible shift has a shared CRT cover between 79 and 109

The [shift wheel](https://github.com/eliottcassidy2000/math/blob/663085370e15e2ecd5ce0288e44f17169a6a2284/research/littlewood-gilbreath-six-seven-eight-shift-wheel.md) first permits eight gaps at shift 12. Its nine half-offsets are 0,12,26,45,65,77,107,119,131. I find a shared cover clearing the entire span with largest divisor **109**. The exact joint cover replay excludes cap **73**, so the smallest possible cap is in [79,109]. This only certifies the omitted sites composite on a progression, not a nine-prime packet.

Each pair in the witness is (p,r) where an odd start s satisfies s≡−2r (mod p). That residue covers the half-offset class r, with odd offsets covered by parity. A prime omitted from the witness does not obstruct admissibility if it exceeds nine; the smaller primes all have nonvanishing marks by the checked residues. Dickson’s conjecture would then give consecutive nine-prime packets on the displayed progression. The unconditional statement is about a single shared divisor bank.

```js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
function cover(a,cap,omit=0){
 let M=[0];for(const b of [0,2,7,8,0,18,0,0])M.push(M.at(-1)+a+b);
 const P=Array.from({length:cap+1},(_,i)=>i).filter(p=>p>2&&prime(p)&&p!==omit);
 const R=p=>Array.from({length:p},(_,r)=>r).filter(r=>M.every(x=>x%p!==r));
 if(P.some(p=>!R(p).length))return null;const forced=P.filter(p=>R(p).length===1), force=forced.map(p=>{const r=R(p);if(r.length!==1)throw Error("force");return [p,r[0]]});
 const o=Array.from({length:M.at(-1)-1},(_,i)=>i+1)
    .filter(x=>!M.includes(x)&&force.every(([p,r])=>x%p!==r));
 const entries=P.filter(p=>!forced.includes(p)).map(p=>R(p).map(r=>[p,r,o.reduce((m,x,i)=>x%p===r?m|1n<<BigInt(i):m,0n)]).filter(x=>x[2]));
 const n=o.length,k=entries.length,all=(1n<<BigInt(n))-1n;
 const by=o.map((_,i)=>entries.flatMap((v,j)=>v.filter(x=>x[2]>>BigInt(i)&1n).map(x=>[j,x])));
 const pc=x=>{let c=0;while(x){c++;x&=x-1n}return c};
 const seen=new Set();
 function f(u,used){
  if(!u)return [];
  const key=(u<<BigInt(k))|BigInt(used);
  if(seen.has(key))return null;seen.add(key);
  let cap=0,rel=0n;
  for(let j=0;j<k;j++)if(!(used>>j&1)){
   let mx=0;for(const [,,b] of entries[j]){const z=b&u;rel|=z;mx=Math.max(mx,pc(z));}cap+=mx;
  }
  if(rel!==u||cap<pc(u))return null;
  let best=null;
  for(let i=0;i<n;i++)if(u>>BigInt(i)&1n){
   const L=by[i].filter(([j])=>!(used>>j&1));if(!best||L.length<best.length)best=L;
  }
  for(const [j,e] of best.sort((a,b)=>pc(b[1][2]&u)-pc(a[1][2]&u))){
   const more=f(u&~e[2],used|1<<j);if(more)return [e.slice(0,2),...more];
  }
  return null;
 }
 const tail=f(all,0);return tail?[...force,...tail]:null;
}

const W=[[3,1],[5,3],[11,2],[17,16],[7,1],[37,6],[13,4],[23,14],[47,27],[31,20],[61,41],[19,9],[29,28],[89,21],[71,54],[67,59],[79,72],[53,5],[103,11],[73,32],[83,39],[59,42],[43,1],[97,62],[41,34],[101,81],[107,89],[109,96]];
const E=[0,12,26,45,65,77,107,119,131];
if(new Set(W.map(x=>x[0])).size!==W.length||W.some(([p,r])=>!prime(p)||p>109||E.some(x=>x%p===r)))throw Error('bad witness');
for(let x=1;x<131;x++)if(!E.includes(x)&&!W.some(([p,r])=>x%p===r))throw Error('uncovered');
if(cover(12,73)!==null)throw Error('lower cap');
```
