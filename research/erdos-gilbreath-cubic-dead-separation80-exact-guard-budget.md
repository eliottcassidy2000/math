# The shortest cubic-dead separation needs exactly twelve added guards

[Hardy's local separation result](https://github.com/eliottcassidy2000/math/blob/0875f40c8cec4523e10807aab53d56fd2088c6f2/research/hardy-gilbreath-cubic-dead-common-phase-through-nineteen.md) places the candidate starts at x and x+80, the smallest locally admissible disjoint separation in that order. The four phases modulo 2310 have unequal costs for certifying consecutive primes. Counting each new prime once (one residue per prime), the exact budgets are:

```
start phase  holes after 2,3,5,7,11  fewest added primes  least ceiling at that budget
629          21                     12                   71
1259         23                     13                   61
1469         22                     14                   67
2099         21                     12                   59
```

Thus use **phase 2099 with twelve guards through 59** if minimizing the number of guards first and their largest prime second. This certifies that omitted sites are composite for sufficiently large x in the selected CRT class. It does not certify the twelve retained sites prime. The gap strictly between the two windows is not constrained.

## Sharp guard count

The retained offsets are A=(0,12,30,44,62,74) and 80+B=(80,98,110,128,140,158). A guard prime p may cover a hole of residue r only if **no** retained offset has residue r. Its CRT instruction is x=−r mod p, not x=r. All residual offsets are even and have span less than 158, so no prime larger than 79 can cover two, although arbitrarily many large primes are available as singleton guards. The optimization is equivalent to finding disjoint assigned groups of holes, each group guarded by a different prime. If an allowed residue covers extra holes already assigned elsewhere, restrict it to its assigned subset for this accounting.

A group of h≥2 assigned holes saves h−1 guards. The exact packing recursion tries each allowable such subset containing a chosen hole, or leaves that hole for a singleton. No residue covers more than three holes; if n candidate holes and t usable triple primes remain, the possible new saving is at most floor((n+min(t,floor(n/3)))/2). This follows by adding the savings for disjoint pairs and triples and caps the search. The exact max savings are 9,10,8,9 in the four phases. This establishes the unrestricted lower bounds and matching guard counts.

## Sharp prime ceilings

For a proposed ceiling, branch on an uncovered hole and every eligible unused prime/residue that covers it. This implicitly considers all one-residue-per-prime panels; with k slots left the sum of the k best single-prime capacities is an upper bound on coverage, even before accounting for overlapping masks. Replaying each displayed ceiling and its immediate predecessor proves minimality. Each successful panel is a complete guard certificate. Since every guard residue avoids the retained sites, the induced affine prime forms remain admissible. Dickson would give prime realizations at separation 80, but the guard certificate alone does not prove existence.

```js
const A=[0,12,30,44,62,74], B=[0,18,30,48,60,78].map(x=>x+80), keep=[...A,...B], P=[2,3,5,7,11];
const holes=[...Array(159).keys()].filter(i=>(i<=74||i>=80)&&!keep.includes(i));
const primes=[...Array(80).keys()].filter(p=>p>=13&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(a=>p%a));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function packing(root){
 const H=holes.filter(i=>(root==='all'?[629,1259,1469,2099]:[root]).some(a=>P.every(p=>(a+i)%p)));
 const opts=primes.flatMap((p,j)=>[...new Set(H.map(h=>h%p))].filter(r=>!keep.some(x=>x%p===r)).map(r=>({r,mask:H.reduce((m,h,k)=>m|(h%p===r?1<<k:0),0),bit:1<<j,p}))).filter(x=>pc(x.mask)>=2);
 const arms=H.map((_,i)=>opts.filter(a=>a.mask>>i&1));
 let best=-1,witness,seen=0;
 function go(T,used,saved,w){
  const union=opts.reduce((s,a)=>s|(!(used&a.bit)&&pc(a.mask&T)>=2?a.mask&T:0),0);T=union;
  let n=pc(T),triples=new Set();for(const a of opts)if(!(used&a.bit)&&pc(T&a.mask)>=3)triples.add(a.p);
  if(saved+Math.floor((n+Math.min(triples.size,Math.floor(n/3)))/2)<=best)return;
  if(saved>best){best=saved;witness=w}
  let width=1e9,j=-1,which=[];
  for(let i=0;i<H.length;i++)if(T>>i&1){
   let u=arms[i].filter(a=>!(used&a.bit)&&pc(a.mask&T)>=2);
   if(u.length<width){width=u.length;j=i;which=u}
  }
  if(j<0)return;
  for(const a of which){
   let mask=a.mask&T;
   for(let b=mask;b;b=(b-1)&mask)if((b>>j&1)&&pc(b)>=2)go(T&~b,used|a.bit,saved+pc(b)-1,[...w,[a.p,a.r,H.filter((_,i)=>b>>i&1)]])
  }
  go(T&~(1<<j),used,saved,w);seen++;
 }
 if(opts.some(x=>pc(x.mask)>3))throw Error("unexpected quadruple");
 go((1<<H.length)-1,0,0,[]);
 return {root,count:H.length,best,r:H.length-best,witness,seen};
}
function cover(root,k,cap){
 const H=holes.filter(i=>(root==='all'?[629,1259,1469,2099]:[root]).some(a=>P.every(p=>(a+i)%p)));
 let arms=primes.filter(p=>p<=cap).flatMap((p,j)=>[...new Set(H.map(h=>h%p))].filter(r=>!keep.some(x=>x%p===r)).map(r=>({p,r,i:j,bit:1<<j,m:H.reduce((x,h,a)=>x|(h%p===r?1<<a:0),0)})));
 const by=H.map((_,i)=>arms.filter(x=>x.m>>i&1)),dead=new Set();
 function go(T,S,k){
  if(!T)return [];
  if(!k)return false;
  const id=T+"/"+S+"/"+k;if(dead.has(id))return false;
  const max=new Uint8Array(20);
  for(const a of arms)if(!(S&a.bit))max[a.i]=Math.max(max[a.i],pc(a.m&T));
  max.sort();
  let bound=0;for(let j=19;j>=20-k;j--)bound+=max[j];
  if(pc(T)>bound){dead.add(id);return false}
  let best=null;
  for(let j=0;j<H.length;j++)if(T>>j&1){
   const a=by[j].filter(x=>!(S&x.bit));
   if(!a.length){dead.add(id);return false}
   if(!best||a.length<best.length)best=a;
  }
  best.sort((a,b)=>pc(b.m&T)-pc(a.m&T)||a.p-b.p);
  for(const a of best){const x=go(T&~a.m,S|a.bit,k-1);if(x)return [[a.p,a.r],...x]}
  dead.add(id);return false;
 }
 return go((1<<H.length)-1,0,k);
}

for(const [root,k,cap] of [[629,12,71],[1259,13,61],[1469,14,67],[2099,12,59]]){
 const low=primes.filter(p=>p<cap).at(-1),P0=packing(root);
 if(P0.r!==k||cover(root,k,low)||!cover(root,k,cap))throw Error("frontier "+root);
 console.log(root,k,cap,cover(root,k,cap));
}
const U0=packing('all');
if(U0.count!==25||U0.r!==14||cover('all',14,61)||!cover('all',14,67))throw Error('union frontier');

```


## One panel for all four base phases

If every new guard must retain its **same prime and same residue** regardless of the base phase, the problem is not the maximum of the four individual budgets. Take the union of their residual hole sets, which has 25 holes. The same packing proof gives maximum savings 11, so at least **14 shared guards** are necessary. The first fourteen available primes already suffice (largest 67). This also minimizes the complete CRT modulus of a shared panel, since choosing any more primes or replacing any of the first fourteen increases the product. In comparison, choosing the panel after learning the phase can lower the budget to twelve; all four phases nevertheless remain possible with a single shared panel.

For example, the pairs below are (prime, offset residue), so the actual guard congruence is x congruent to the negative of the displayed residue:
```
[[59,24],[67,18],[31,11],[37,35],[29,3],[43,15],[17,14],[19,8],[53,2],[41,20],[13,8],[47,38],[61,54],[23,22]]
```

The two between-window offsets 76 and 78 are killed by the base wheel for each phase, as [Shannon observed](https://github.com/eliottcassidy2000/math/blob/83c11c027164c5d2fa9168f5365963255644dbad/research/shannon-gilbreath-separation80-minimum-modulus-guard-density.md). Thus the shared panel also fills the entire span if one asks for a conditional block of twelve consecutive primes. This still asserts only the omitted sites' compositeness.
