# The seventh Gilbreath gap separates the two realized shifts

Both shifts 3 and 6 have certified [six-gap consecutive-prime packets](https://github.com/eliottcassidy2000/math/blob/3186061978b6d6b449f72646f12fc4efae0458fa/research/ramanujan-gilbreath-all-six-gap-sharp-cover.md). The next required half-gap is a itself. At a=3 this introduces an eighth mark at half-offset 56. The eight marks cover all residues modulo 5, so no such prime packet can start above 5, consecutively or otherwise. At a=6 the eighth mark is at half-offset 77; the eight marks remain admissible and clearing every interior position requires sharp divisor cap **59**, up from 53 at six gaps.

In fact the prime-wheel test for these eight marks has exactly six viable classes modulo 30: **0, 6, 12, 15, 21, 27**. Only primes 2,3,5,7 can obstruct eight marks. Parity is fixed. At 7 an exhaustive seven-residue check finds no bad shift at the eight-mark length, independently of the other constraints. For a=6 an additional flat step (ninth mark at 83) then fills all residues modulo 5, so this shift cannot continue indefinitely even if the sharp 59-cover is realized by a prime tuple. In the cover, the next prescribed mark is a local admissibility check and the whole open intervals are a separate joint incidence budget.

For a=6 the half-offset mask witness at cap 59 is given below. It clears the seven gaps in one common CRT start. At any sufficiently large start in that class, every omitted position has a proper divisor. It is admissible for the eight designated forms (all primes through 59 are already accounted for, and the other primes have >8 residues). Dickson would give infinitely many prime packets there. The certificate does not alone prove an actual eight-prime packet or a Gilbreath wall statement.

```js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
function cover(a,cap,omit=0){
 let M=[0];for(const b of [0,2,7,8,0,18,0])M.push(M.at(-1)+a+b);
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

const E=a=>[0,2,7,8,0,18,0].reduce((v,b)=>[...v,v.at(-1)+a+b],[0]);
const A=Array.from({length:30},(_,a)=>a).filter(a=>[3,5,7].every(p=>new Set(E(a).map(x=>x%p)).size<p));
if(A.join()!=='0,6,12,15,21,27'||Array.from({length:7},(_,a)=>a).some(a=>new Set(E(a).map(x=>x%7)).size===7))throw Error('admissibility');
if(new Set([...E(6),83].map(x=>x%5)).size!==5||new Set(E(3).map(x=>x%5)).size!==5)throw Error('bad fifth-prime wall');
const W=[[3,1],[5,3],[31,29],[47,12],[43,11],[7,2],[11,2],[23,20],[19,7],[59,15],[41,17],[29,21],[37,32],[17,5],[13,10],[53,42]];
if(cover(6,53)!==null||W.length!==16||new Set(W.map(x=>x[0])).size!==16||
 W.some(([p,r])=>!prime(p)||p>59||E(6).some(e=>e%p===r)))throw Error('cap or illegal');
for(let j=1;j<77;j++)if(!E(6).includes(j)&&!W.some(([p,r])=>j%p===r))throw Error('uncovered');
```
