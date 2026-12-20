# One erased guard report has sharp cutoffs on three cap-seven shapes

A guard is one odd prime and one start residue that avoids every marked prime site and forces divisibility at one or more skipped odd sites. Parity is trusted. To survive erasing the divisibility report from any one such prime, each skipped odd site must receive **two distinct guards**. This concerns the completeness of the composite certificate; it does not claim that prime marks are automatically certified or remain prime after a change of start.

| Half-gap word | Length | Skipped odd sites | Least possible largest guard prime | Least possible number of odd guards |
|:--|--:|--:|--:|--:|
| 765154515673 | 9 | 43 | 131 | 31 |
| 6515451545156 | 10 | 40 | 113 | 29 |
| 37651545154515673 | 14 | 56 | 163 | 37 |

The first is the shape of the [actual nine-run](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js); the second is also the unique cap-six length-ten frontier. The corresponding clean least largest primes are 37, 37 and 43. No assertion about a second divisor at the actual start is made here: the new CRT phases are freely chosen. This extends the [earlier shape-level erasure test](https://github.com/eliottcassidy2000/math/blob/f393b8de9dcdb0c871d675a6fe20b84f8d0adb8b/research/heraclitus_gilbreath_thirteen_site_one_guard_erasure_sharp_crt_modulus.md) and is the guard-system analogue of [Shannon's whole-lane erasure bank](https://github.com/eliottcassidy2000/math/blob/e4d636f169a7a5fe4aaff835e5c15c129b19931a/research/shannon-elliptic-sparse-multiquadratic-lanes-and-sperner-erasure.md). Unlike recovery of information there, this is a twofold covering problem.

## Exact separation of the multi-site head and singleton tail

All offsets are even. If the span is H and an odd prime p exceeds H/2, two distinct offsets cannot coincide modulo p: a positive difference divisible by p would have to be an even multiple of p, hence at least 2p. Thus all primes above H/2 are *fully interchangeable singleton guards*. Every hole may use any such prime without hitting a mark or another hole. This exact threshold is half the physical span, not the span.

For the small primes, record the mask of holes hit at least once and the mask hit at least twice. A mask chosen at a prime adds one unit precisely at the still-unsaturated holes it hits. Maximize the number of units filled by the small primes: the optimum is 70 of 86, 66 of 80, and 95 of 112 respectively. So the large-prime tails require exactly 16, 14, and 17 singleton primes; the last of the first that many primes above H/2 is the sharp cutoff in the table. The head maximum can preinstall a prime with only one nonempty safe mask, because doing so never weakens coverage.

To minimize the total number instead, maximize small-prime units filled **minus the number of small primes used**, allowing primes to be omitted. A small prime that currently fills at most one unit can be omitted and replaced by one fresh singleton without increasing the total. The certified maxima of this saving are 55, 51, and 75. The program prunes only by the sum of independent remaining per-prime capacities (minus one each, truncated at zero, for the count objective) and memoizes dominated states. The emitted witnesses are directly checkable by counting divisors from the chosen bank at every hole.

```js
function robust(W){
 const Z=[0];for(const d of W)Z.push(Z.at(-1)+2*+d);
 const H=Z.at(-1),B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(j=>!Z.includes(j)), A=(1n<<BigInt(B.length))-1n;
 const P=Array.from({length:600},(_,p)=>p).filter(p=>p>2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
 const C=P.filter(p=>2*p<=H).map(p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(b=>b%p!==r)).map(r=>[p,r,B.reduce((s,b,j)=>b%p===r?s|1n<<BigInt(j):s,0n)]).filter(x=>x[2]));
 const weight=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 
 function find(costOnly){
   const forced=costOnly?[]:C.filter(q=>q.length===1).flat();
   const blocks=C.filter(q=>q.length>(costOnly?0:1)).sort((a,b)=>a.length-b.length);
   let a=0n,b=0n;for(const [p,r,u] of forced){b|=a&u;a|=u;}
   let best=-1, sol=null, nodes=0;
   const seen=Array.from({length:blocks.length},()=>new Map());
   function go(i,a,b,v,T){
     nodes++;const score=v-(costOnly?T.length:0);
     if(i===blocks.length){if(score>best){best=score;sol={a,b,T};}return;}
     const D=A^b;let cap=0;
     for(let j=i;j<blocks.length;j++){
       let m=Math.max(...blocks[j].map(x=>weight(x[2]&D)));
       cap+=costOnly?Math.max(0,m-1):m;
     }
     if(score+cap<=best)return;
     const key=String(a)+":"+String(b);if((seen[i].get(key)??-Infinity)>=score)return;seen[i].set(key,score);
     const Q=blocks[i].map(x=>[x,weight(x[2]&D)]).sort((x,y)=>y[1]-x[1]);
     for(const [[p,r,x],k] of Q){if(costOnly&&k<=1)continue;go(i+1,a|x,b|(a&x),v+k,[...T,[p,r]]);}
     if(costOnly)go(i+1,a,b,v,T);
   }
   go(0,a,b,weight(a)+weight(b),forced.map(([p,r])=>[p,r]));
   const deficit=B.flatMap((j,i)=>Array(2-Number((sol.a>>BigInt(i))&1n)-Number((sol.b>>BigInt(i))&1n)).fill(j));
   const tail=P.filter(p=>2*p>H).slice(0,deficit.length);
   return {best,nodes,missing:deficit.length,n:sol.T.length+deficit.length,cap:tail.at(-1),guard:[...sol.T,...deficit.map((j,i)=>[tail[i],j%tail[i]])]};
 }
 return {W,H,holes:B.length,cutoff:find(false),minCount:find(true)};
}
for(const [w,p,n] of [["765154515673",131,31],["6515451545156",113,29],["37651545154515673",163,37]]){
  const r=robust(w);
  if(r.cutoff.cap!==p||r.minCount.n!==n)throw Error(w);
  console.log(r);
}
```
