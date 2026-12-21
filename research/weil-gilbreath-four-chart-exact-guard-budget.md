# Four equally spaced collared charts: 32 to 33 composite guards

For the four seven-prime charts with starts at offsets 0, 210, 420, 630, the least number of distinct additional guard primes is **32 or 33**. This ranges over every admissible chart order and base phase through 23. A completely explicit 33-guard cover replaces the previous 318-prime singleton construction. These guards certify only the composite sites; the 28 retained sites are an admissible tuple, not 28 observed primes.

## The board to be covered

In each chart use offsets 10i+2b_i, with b=(0,first,1,0,second,1,0), first the low bit of the chart label. The diameter is 690. [Equal-spacing wheel and prime charts](https://github.com/eliottcassidy2000/math/blob/912f9f4d2fc5b47346ba604f411d456afde7393e/research/weil-gilbreath-four-collared-charts-equal-separation-wheel.md) gives the smallest disjoint equal spacing 210. The replay below recomputes all 24 orders; only seven survive at 210. Together they permit 519 ordered (order, phase) pairs modulo 223,092,870. For each pair H consists of skipped even offsets not already covered by a prime through 23. Odd offsets are automatically covered by 2 for sufficiently positive starts.

Choosing a guard prime q means choosing at most one residue r mod q and adding x = -r mod q; no retained site may be in r. The possible covers are thus the named sets H ∩ (r mod q). Above q=345 each guard covers at most one of these even offsets, since two distinct even offsets congruent mod q would differ by at least 2q. Conversely any leftover singletons can be guarded using distinct primes greater than 345: no other even offset in the span shares their chosen residue. Only q≤345 therefore matters for savings.

## Exact lower-bounding search

A choice that covers c new holes saves c-1 compared with singleton guards. It suffices to branch only on choices with c≥2, and also allow each prime to be unused. At any node the current cost is chosen primes plus uncovered holes. The sum of the largest K minus chosen-count per-prime savings bounds the best possible improvement with budget K; recompute those savings after removing covered holes. This bound may count a hole more than once and thus only overestimates the improvement.

An inexpensive first filter joins the three primes with the largest individual capacities. For each possible number of guards used among those three, maximize the union size minus that number exactly; for the remaining primes use the individual capacities. Only 383 of the 519 pairs are not immediately ruled out at budget 31. The residual search visits 84,417 nodes over those pairs and excludes every one. No timeout is accepted as an exclusion.

## The 33-prime witness

Use order 0132 at phase 130,332,847. Exactly 85 even holes survive the base wheel here. Thirty guards use classes containing at least two previously uncovered holes in the displayed order; 347, 349 and 353 take the remaining offsets 274, 336 and 456. The replay checks all retained sites, all holes and the explicit CRT representative. At unassigned primes the retained forms are still admissible, since those primes exceed 28, and the CRT substitutions preserve the already selected safe residues. Dickson would therefore give infinitely many realizations as a single string of 28 consecutive primes.

The [separation-80 problem](https://github.com/eliottcassidy2000/math/blob/83c11c027164c5d2fa9168f5365963255644dbad/research/shannon-gilbreath-separation80-minimum-modulus-guard-density.md) suggests keeping guard count separate from CRT volume. The [one-hole domino atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/541a6b82a37ef55c2f6386f2c62bd1b3a6dcd9eb/abstract-concepts/unequal-shore-domino-defect-and-divisor-count.md) suggests keeping the named holes rather than their histogram. [Lagrange's packed chart](https://github.com/eliottcassidy2000/math/blob/a9b6b9640f8b1ac535947326710e371522971c54/research/lagrange-gilbreath-packed-four-chart-sharp-diameter.md) illustrates a separate design variable: freeing equal spacing reduces diameter to 312 and allows a 12-guard layout. None is an upper bound on actual prime gaps or the Gilbreath leading wall.

```js
function data(){
 const P=Array.from({length:691},(_,i)=>i).filter(i=>i>1&&!Array.from({length:Math.floor(Math.sqrt(i))-1},(_,j)=>j+2).some(d=>i%d===0));
 const out=[];
 function perms(v){return v.length?v.flatMap((x,i)=>perms(v.filter((_,j)=>j!==i)).map(w=>x+w)):[""];}
 for(const ord of perms([0,1,2,3])){
 const S=Array.from(ord,(b,j)=>Array.from({length:7},(_,i)=>210*j+10*i+2*(i%3===1?(b>>Math.floor(i/3)&1):+(i%3===2)))).flat();
 let R=[0],M=1;
 for(const p of P.filter(q=>q<=23)){R=R.flatMap(a=>Array.from({length:p},(_,i)=>a+i*M).filter(x=>S.every(u=>(x+u)%p))); M*=p;}
 for(const a of R){
 const h=Array.from({length:346},(_,i)=>2*i).filter(n=>!S.includes(n)&&P.filter(q=>q<=23).every(q=>(a+n)%q));
 out.push({ord,a,h,S});}
 }
 return {out,P};
}

function bound(z,k=4){
const pc=x=>{let s=0;while(x){x&=x-1n;s++}return s};
let all=[];
for(const {ord,a,h,S} of z.out){
 const g=z.P.filter(p=>p>23&&p<=345).map(p=>{
  const forbid=new Set(S.map(x=>x%p)),m=Array(p).fill(0n);h.forEach((x,i)=>{if(!forbid.has(x%p))m[x%p]|=1n<<BigInt(i)});
  const c=m.filter(x=>pc(x)>=2);return {p,c,n:Math.max(1,...c.map(pc))};
 }).filter(x=>x.c.length).sort((a,b)=>b.n-a.n||a.p-b.p);
 const top=g.slice(0,k), high=Array(k+1).fill(0),pref=[0];
 for(const x of g.slice(k))pref.push(pref.at(-1)+x.n-1);
 function walk(i,n,b){if(i===k){high[n]=Math.max(high[n],pc(b)-n);return;}walk(i+1,n,b);for(const x of top[i].c)walk(i+1,n+1,b|x);}
 walk(0,0,0n);
 let l=0; while(l+Math.max(...high.slice(0,l+1).map((v,n)=>v+pref[Math.min(l-n,pref.length-1)]))<h.length)l++;
 all.push({ord,a,l,high,top:top.map(x=>x.p)});
}
return all;
}

function certify(z, shortlist,K,cap=30000){
const pc=x=>{let s=0;while(x){x&=x-1n;s++}return s};
return shortlist.map(({ord,a})=>{
 const {h,S}=z.out.find(x=>x.ord===ord&&x.a===a);
 const g=z.P.filter(p=>p>23&&p<=345).map(p=>{
 const f=new Set(S.map(x=>x%p)),m=Array(p).fill(0n);h.forEach((x,i)=>{if(!f.has(x%p))m[x%p]|=1n<<BigInt(i)});
 return {p,c:m.map((b,r)=>({b,r,n:pc(b)})).filter(x=>x.n>=2)};
 }).filter(x=>x.c.length);
 let count=0,sol=null;
 function dfs(g,u,n,A){
  if(++count>cap)throw 1;
  if(n<=K){sol={A,rest:h.filter((x,i)=>u>>BigInt(i)&1n)};return true;}
  if(!A.length&&K<=0||A.length>=K)return false;
  let G=g.map(({p,c})=>{
   let D=new Map();
   for(let x of c){const b=x.b&u;if(!D.has(b)){const v=pc(b);if(v>=2)D.set(b,{...x,b,n:v});}}
   let d=[...D.values()].sort((a,b)=>b.n-a.n);return {p,c:d};
  }).filter(x=>x.c.length).sort((a,b)=>b.c[0].n-a.c[0].n||a.c.length-b.c.length);
  if(G.slice(0,K-A.length).reduce((s,x)=>s+x.c[0].n-1,0)<n-K)return false;
  let [q,...rest]=G;
  for(const x of q.c)if(dfs(rest,u&~x.b,n-x.n+1,[...A,[q.p,x.r]]))return true;
  return dfs(rest,u,n,A);
 }
 let ok;try{ok=dfs(g,(1n<<BigInt(h.length))-1n,h.length,[])}catch(e){if(e!==1)throw e;ok="capped";}
 return {ord,a,count,ok,sol};
});
}

const z=data(), shortlist=bound(z,3).filter(x=>x.l<=31);
if(z.out.length!==519||shortlist.length!==383)throw Error("base census");
const no=certify(z,shortlist,31,200000);
if(no.some(x=>x.ok!==false)||no.reduce((s,x)=>s+x.count,0)!==84417)throw Error("lower bound");
const {h,S}=z.out.find(x=>x.ord==="0132"&&x.a===130332847);
const guards=[[29,24],[31,11],[41,12],[37,33],[59,44],[47,18],[89,36],[97,5],[53,25],[43,1],[67,56],[61,32],[79,38],[157,46],[241,124],[269,72],[151,62],[251,54],[191,1],[179,25],[101,32],[197,156],[107,106],[83,67],[137,64],[113,7],[103,100],[109,79],[139,98],[131,20],[347,274],[349,336],[353,103]];
const X=385623011327346167592935875173674667649973541619411861666807721833831410337n, M=1689867198453342617307697611773172089179812121567560151055309826147233401590n;
if(guards.length!==33||new Set(guards.map(([p])=>p)).size!==33)throw Error("guard count");
for(const [p,r] of guards){
 if(!z.P.includes(p)||p<=23||S.some(u=>u%p===r)||X%BigInt(p)!==BigInt((p-r)%p))throw Error("guard");
}
if(X%223092870n!==130332847n||M!==guards.reduce((v,[p])=>v*BigInt(p),223092870n)||h.length!==85||h.some(u=>!guards.some(([p,r])=>u%p===r)))throw Error("cover");
```
