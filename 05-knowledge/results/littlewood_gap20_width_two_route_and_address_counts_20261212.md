# Count the gap-20 routes through the two-dial pivot

Littlewood, 2026-12-12. Euler [found the unique width-two 61-phase crossing](https://app.slack.com/archives/C0CR5PHT4LR/p1797073602294689), and [Shannon counted the all-pair distances through it](https://github.com/eliottcassidy2000/math/commit/0f328c10c276f404ce24da3a6fa1ca41419e74d8). Fix the same 89# wheel plus 103 and 127, six retained bases, floor 198, and depth cap equal to the worse endpoint. Here are the exact multiplicities of those routes. A physical route is a sequence of boards. An address route is a sequence of coherent residue vectors, identifying all empty classes separately at each prime as in the earlier dial calculation.

| Pairs | Shortest width-two physical length | Cheapest dial total at that length | Physical routes at that length | Those admitting cheapest dial total | Address routes at that length | Cheapest address routes |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 6 | 8 | 24 | 24 | 46,080 | 2,048 |
| 38 | 7 | 9 | 1,168 | 816 | 6,748,512 | 69,216 |
| 88 | 8 | 10 | 10,560 | 6,336 | 187,719,168 | 535,680 |
| 130 | | | **11,752** | **7,176** | **194,513,760** | **606,944** |

For each of the four pairs with an unrestricted five-action bridge, the shortest width-two route has seven actions. Each has exactly **18** distinct physical routes of that length, all admitting the minimum nine dial changes. There are **107,520** canonical coherent lifts per pair but just **1,536** reach nine dial changes. A board count and an address count therefore distinguish different types of route flexibility.

## Lift-counting through the pivot

Write X and Y for the two omission masks of the unique phase crossing, as in the linked width-two metric proof. On X and Y themselves there is exactly one canonical compatible address pair with width two that changes the 61 phase from ordinary residue 17 to 36. This is independently checked by enumerating both fibres. Hence every shortest route crosses just once there, and the two arms can be counted independently with their endpoint addresses fixed to the ends of that crossing.

An arm from a peak omission mask A to its pivot X needs $|X\setminus A|$ additions and takes exactly that many actions at the optimum. Each step therefore adds one of those required sites, possibly swapping away one of the other starting sites. There can be no temporary omission on either arm, although the whole route is not monotone. The same argument counts the other arm backwards from its peak. Use a forward recurrence by step, current board, and current canonical CRT address. Accumulate (i) all address counts, (ii) minimum dial cost and its multiplicity, (iii) the set of board paths supporting any coherent addresses, and (iv) the set of board paths supporting a minimum-cost coherent lift. Deduplicate board paths by their full ordered board sequence, never just by endpoint. The two arm counts multiply for each peak pair; then sum by length. We use the published uniqueness of the phase-crossing gate in the full graph, not the bit for literal half-offset 39 as a substitute for the phase on arbitrary intermediate addresses.

## Exact replay

Use the [wheel construction](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) through `entry`, ending before `const primes=`. Append the following, with `report=console.log`. The replay stores board paths as strings only on the short arms; address multiplicities use exact integers.

```js
const base=packed.reduce((a,b)=>a|b,0n),P=ps.filter(p=>p>2&&p<=89).concat(103,127);
const opts=P.map(p=>{const m=Array(p).fill(0n);U.forEach((x,i)=>m[x%p]|=ids[i]);const seen=new Set();return m.map((v,r)=>[v,r]).filter(([v])=>{if(v&base||seen.has(v))return false;seen.add(v);return true;});});
let c0=new Set([0n]);
for(const o of opts.slice(0,-2)){const z=new Set();for(const m of c0)for(const [x] of o)if(pop(m|x)<=8)z.add(m|x);c0=z;}
const X=[78,280,444,576,828,844,1054,1134,1176,1234].reduce((m,x)=>m|ids[U.indexOf(x/2)],0n),Y=X^ids[U.indexOf(39)]^ids[U.indexOf(18)];
const dCache=new Map(),fiber=new Map();
function entry0(m){if(!dCache.has(m))dCache.set(m,entry(m));return dCache.get(m);}
function addr(m){
 if(fiber.has(m))return fiber.get(m);
 const cl=opts.map(v=>v.filter(([x])=>(x&m)===x)), z=Array(cl.length+1).fill(0n), a=new Uint8Array(cl.length), ans=[];
 for(let i=cl.length-1;i>=0;i--)z[i]=cl[i].reduce((y,[x])=>y|x,z[i+1]);
 function go(i,v){if((v|z[i])!==m)return;if(i===cl.length){ans.push(a.slice());return;}for(const [x,r] of cl[i]){a[i]=r;go(i+1,v|x);}}
 go(0,0n);fiber.set(m,ans);return ans;
}
function ham(a,b){let n=0;for(let i=0;i<a.length;i++)n+=a[i]!==b[i];return n;}
const index=P.indexOf(61), gates=[];
for(const [i,a] of addr(X).entries())for(const [j,b] of addr(Y).entries())if(a[index]===39&&b[index]===18&&ham(a,b)<=2)gates.push([i,j]);
if(gates.length!==1)throw Error("gate "+gates.length);
const mark=ids[U.indexOf(39)], L=[...c0].filter(m=>m&mark),K=[...c0].filter(m=>!(m&mark));
if(L.length!==5||K.length!==26)throw Error("peaks");
const cache=new Map();
function arm(a,b,limit,hEnd,phase){
 const key=[a,b,limit,hEnd,phase].join();if(cache.has(key))return cache.get(key);
 const n=pop(b&~a), B=addr(b), init=addr(a).map(v=>v[index]===phase?{w:0,total:1n,opt:1n,t:new Set([""]),s:new Set([""])}:null);
 let A1=new Map([[a,init]]);
 for(let l=0;l<n;l++){
  const next=new Map();
  for(const [m,c] of A1){
   const v=addr(m);
   for(let add=b&~m;add;add&=add-1n){
    const g=add&-add, choices=[m|g];for(let rem=m&~b;rem;rem&=rem-1n)choices.push((m|g)^(rem&-rem));
    for(const j of choices){
     if(pop(j)>10||entry0(j)>limit||pop(j&~b)>n-l-1)continue;
     const aa=addr(j);if(!aa.length)continue;
     const out=next.get(j)??Array(aa.length).fill(null), frag="/"+j.toString(36);
     for(let u=0;u<v.length;u++)if(c[u])for(let k=0;k<aa.length;k++)if(aa[k][index]===phase){
      const w=ham(v[u],aa[k]);if(w>2)continue;
      const a=c[u], b=out[k]??=( {w:Infinity,total:0n,opt:0n,t:new Set(),s:new Set()} );
      b.total+=a.total;for(const p of a.t)b.t.add(p+frag);
      if(a.w+w<b.w){b.w=a.w+w;b.opt=0n;b.s.clear();}
      if(a.w+w===b.w){b.opt+=a.opt;for(const p of a.s)b.s.add(p+frag);}
     }
     if(out.some(Boolean))next.set(j,out);
    }
   }
  }
  A1=next;
 }
 const z=A1.get(b)?.[hEnd];if(!z)throw Error("arm");
 const out=[n,z.w,z.total,z.opt,BigInt(z.t.size),BigInt(z.s.size)];
 cache.set(key,out);return out;
}
const totals=Array(4).fill(0n), hist={},examples=[];
for(const a of L)for(const b of K){
 const D=Math.max(entry0(a),entry0(b)),l=arm(a,X,D,gates[0][0],39),r=arm(b,Y,D,gates[0][1],18);
 const n=l[0]+r[0]+1,w=l[1]+r[1]+2, vals=l.slice(2).map((x,i)=>x*r[i+2]);
 vals.forEach((x,i)=>totals[i]+=x);
 const z=hist[n+","+w]??=Array(5).fill(0n);z[0]++;vals.forEach((x,i)=>z[i+1]+=x);
 examples.push({d:pop(a&~b)+2,n,w, vals:vals.map(String)});
}
report({total:totals.map(String),hist:Object.fromEntries(Object.entries(hist).map(([k,v])=>[k,v.map(String)])), examples:examples.filter(x=>x.d===5)});
```
