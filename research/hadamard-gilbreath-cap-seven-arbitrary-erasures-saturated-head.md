# Two erasures saturate the small-prime head on three cap-seven guards

This extends the [one-erasure head/tail calculation](https://github.com/eliottcassidy2000/math/blob/862c9950f3815a106a4c90f9048762d59b1dc56c/research/littlewood-gilbreath-cap-seven-one-erasure-sharp-guard-cutoffs.md). To survive e erased odd-prime divisibility reports, each omitted site needs r=e+1 **distinct** guard primes. Parity is trusted. This is about choosing CRT phases, not a second divisor at a fixed observed prime start.

| Word | Span | Holes | Two erasures: minimum cutoff | Two erasures: minimum count |
|---|---:|---:|---:|---:|
| 765154515673 | 110 | 43 | 373 | 73 |
| 6515451545156 | 106 | 40 | 337 | 67 |
| 37651545154515673 | 146 | 56 | 467 | 90 |

**Every higher erasure level now has a closed answer.** For coverage multiplicity r≥3, the minimum number of odd primes is respectively
```
43r−56, 40r−53, 56r−78.
```
The minimum maximum prime is respectively the (43r−71)-th prime above 55, the (40r−68)-th above 51, and the (56r−98)-th above 73.

## Why saturation ends the search

At a head prime p≤span/2, let cₚ be the largest size of any residue mask avoiding the marks. A single phase chooses at most one mask per prime and therefore adds at most cₚ units of coverage. For the minimum-count objective it saves at most max(cₚ−1,0) primes compared with using a tail singleton for every unit. Above half the span, two even offsets cannot collide modulo an odd prime: a nonzero collision would have difference at least 2p. Every such tail prime can therefore be assigned to any one outstanding unit, and cannot fill two.

The replay finds a choice of **individually largest masks** with no site used more than three times, for each shape. This reaches the additive head ceiling at r=3, and the same choice reaches it for every r≥3. It simultaneously reaches the count saving: choosing all primes with nonzero masks saves exactly the sum of cₚ−1; a prime with cₚ=1 can merely replace an equivalent singleton. At r=2 the additive ceilings really are unattainable: the exact maximum head loads are 70,66,95 versus the additive limits 71,68,98. So threefold coverage is the first saturation level on every row.

The program stores the masks of sites already covered at least 1, 2, …, r times. A new head mask adds one unit at each unsaturated site it covers. The sum of per-prime independent capacities on those unsaturated sites is a rigorous upper bound on every continuation. Memoization compares only identical layered masks at the same recursion depth. Both optimizing witnesses are replayed explicitly; the arbitrary-r statement thereafter uses the same saturated head, not extrapolation.

~~~js
function ladder(W){
 const Z=[0];for(const d of W)Z.push(Z.at(-1)+2*+d);
 const H=Z.at(-1),B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(j=>!Z.includes(j)),A=(1n<<BigInt(B.length))-1n;
 const P=Array.from({length:1800},(_,p)=>p).filter(p=>p>2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
 const C=P.filter(p=>2*p<=H).map(p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(b=>b%p!==r)).map(r=>[p,r,B.reduce((s,b,j)=>b%p===r?s|1n<<BigInt(j):s,0n)]).filter(x=>x[2]));
 const wt=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const maxEach=C.map(L=>Math.max(0,...L.map(x=>wt(x[2]))));const raw=maxEach.reduce((a,b)=>a+b,0), rawNet=raw-maxEach.filter(x=>x).length;
 const any=C.map(L=>L.reduce((a,b)=>a|b[2],0n));const maxLocal=Math.max(...B.map((b,i)=>any.filter(x=>(x>>BigInt(i))&1n).length));
 function find(r,cost){
  const forced=cost?[]:C.filter(q=>q.length===1).flat();
  const blocks=C.filter(q=>q.length>(cost?0:1)).sort((a,b)=>a.length-b.length);
  let ac=Array(r).fill(0n);const put=(s,x)=>s.map((a,j)=>a|(j?s[j-1]&x:x));
  for(const [p,a,x]of forced)ac=put(ac,x);
  let best=-1,ans=null,nodes=0;const memo=blocks.map(()=>new Map());
  function go(i,s,sc,T){nodes++;
   if(i===blocks.length){if(sc>best){best=sc;ans=[s,T];}return;}
   const D=A^s.at(-1);let cap=0;
   for(let j=i;j<blocks.length;j++){let m=0;for(const x of blocks[j])m=Math.max(m,wt(x[2]&D));cap+=Math.max(0,m-cost);}
   if(sc+cap<=best)return;
   const key=s.join(':');if((memo[i].get(key)??-Infinity)>=sc)return;memo[i].set(key,sc);
   const Q=blocks[i].map(x=>[x,wt(x[2]&D)-cost]).sort((a,b)=>b[1]-a[1]);
   for(const [[p,a,x],gain] of Q){if(cost&&gain<=0)continue;go(i+1,put(s,x),sc+gain,[...T,[p,a]]);}
   if(cost)go(i+1,s,sc,T);
  }
  go(0,ac,ac.reduce((a,b)=>a+wt(b),0),forced.map(x=>x.slice(0,2)));
  const [s,T]=ans,need=B.flatMap((b,i)=>Array(r-s.filter(x=>(x>>BigInt(i))&1n).length).fill(b));
  const tail=P.filter(p=>2*p>H).slice(0,need.length);
  const proof=[...T,...need.map((b,i)=>[tail[i],b%tail[i]])];
  if(need.length!==tail.length||B.some(b=>proof.filter(([p,a])=>b%p===a).length<r)||Z.some(z=>proof.some(([p,a])=>z%p===a)))throw Error("bad witness");
  return {best,n:proof.length,peak:tail.at(-1),nodes,proof};
 }
 return {W,H,holes:B.length,raw,rawNet,maxLocal,find};
}
const rows=[["765154515673",70,131,31,71,373,73],["6515451545156",66,113,29,68,337,67],["37651545154515673",95,163,37,98,467,90]];
for(const [w,a,p,n,b,q,m] of rows){
 const R=ladder(w), out=[2,3].map(r=>[R.find(r,0),R.find(r,1)]);
 if(out[0][0].best!==a||out[0][0].peak!==p||out[0][1].n!==n||
    out[1][0].best!==b||out[1][0].peak!==q||out[1][1].n!==m||
    out[1][0].best!==R.raw||out[1][1].best!==R.rawNet)throw Error(w);
 console.log({w,H:R.H,holes:R.holes,raw:R.raw,rawNet:R.rawNet,certificates:out});
}
~~~
