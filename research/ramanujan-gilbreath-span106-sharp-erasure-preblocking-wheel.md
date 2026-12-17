# The six minimum-span Gilbreath tapes admit sharp fault-tolerant preblocking

At the [actual span-106 witness](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md), one lost prime guard forces a huge replacement divisor, as in the [fixed-start factorization census](https://github.com/eliottcassidy2000/math/blob/5d565e73e6d0b0b8b3ea32a3720018b94ffecc77/research/gilbreath-span106-one-erasure-exact-guard-bank.md). Now the start is free: choose a CRT progression whose odd holes are covered twice before any primes are found. Parity is initially trusted, so guards may be erased only at odd primes.

For the six minimum-span tapes in the [original clean-wheel order](https://github.com/eliottcassidy2000/math/blob/f4f59e1a9e3c766ff19a777e82048f1fc0c3ccda/research/ramanujan-gilbreath-shortest-tapes-force-consecutivity-wheel.md), the exact minimum largest guard with one lost odd-prime report is:
    
    139, 131, 131, 113, 151, 139.

The actual-witness shape is the sixth. If 2 itself can be erased, then for that shape the corresponding minimum lies between **139 and 181**, inclusive. The upper bound in the latter model is constructive, not claimed optimal.

## Exact shared-core reduction

A chosen odd prime p covers one residue of half-offsets h in n+2h; that residue must contain no marked half-offset. The odd holes are in [1,52], so every p>53 can supply any one single guard but never two different holes. For a choice of one allowed residue per odd prime through 53, count the remaining demand as the sum, over odd holes, of max(0,2−coverage). Since CRT makes distinct prime choices independent, the minimum number of large primes equals the smallest residual demand. It is attained by dedicating the first available large primes to the individual deficits, with two different primes when a hole needs both. The six exact residual demands are 18,16,16,14,20,18. This proves the cutoffs, not just feasibility.

The search keeps one bit mask for holes needing any coverage and one for holes needing two. Dropping a helpful mask to choose a residue that hits no hole is never required, so neutral choices may be omitted whenever at least one helpful choice exists. If a prime has just one helpful mask, choose it up front. A branch with remaining demand D cannot beat the best already seen if D minus a bound on future credit is no better. Use both the sum of maximum surviving mask sizes at each remaining prime and the reachable demand count (a second credit requires the hole to occur at two distinct remaining primes). Each bound can only overestimate future gain.

For tape six, a canary progression protecting every odd hole after one erasure is
    n ≡ 7500662772202981439454402612039602172452027124829952077
    mod 10014646650599190067509233131649940057366334653200433090.
Take n>139. No marked value is divisible by a guard prime. Each even-valued hole is composite by parity. Nothing here claims this progression contains a simultaneous prime tuple.

## Replay and certificate for erasing parity too

If 2 itself can fail, every formerly even-valued hole needs one odd guard (then it also has its parity guard), whereas every odd-valued hole still needs two odd guards. Below use whole offsets for the all-parity-erasure certificate. The 26 odd primes through 103 leave 15 individual credits. Assign the first 15 odd primes beyond 106 to those, reaching 181. The 139 lower bound follows from the odd-hole demand alone.

```js

function optimize(T,d){
const H=Array.from({length:52},(_,i)=>i+1).filter(x=>!T.includes(2*x));
const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
let base=(1n<<BigInt(H.length))-1n,U=base,V=d===2?U:0n;
const P=ps.map(p=>{let m=new Map();for(let i=0;i<H.length;i++){let r=H[i]%p;if(!T.some(t=>t/2%p===r))m.set(r,(m.get(r)??0n)|(1n<<BigInt(i)));}return [p,[...m].sort((a,b)=>pop(b[1])-pop(a[1]))]});
let fixed=[],A=[];
for(const [p,m] of P){
 if(m.length===1){let [r,b]=m[0];fixed.push([p,r]);U=(U&~b)|(V&b);V&=~b;}
 else if(m.length)A.push([p,m]);
}
A.sort((a,b)=>pop(b[1][0][1])-pop(a[1][0][1])||a[1].length-b[1].length);
const union=A.map(a=>a[1].reduce((s,x)=>s|x[1],0n));
let best=Infinity,choice=[],ans=[],nodes=0;
function go(j,u,v){
 nodes++;
 const cost=pop(u)+pop(v);if(j===A.length){if(cost<best){best=cost;ans=choice.slice();}return;}
 let cap=0,r=0n,r2=0n;
 for(let k=j;k<A.length;k++){const W=union[k];r2|=W&r;r|=W;cap+=Math.max(...A[k][1].map(x=>pop(x[1]&u)));}
 if(cost-Math.min(cap,pop(u&r)+pop(v&r2))>=best)return;
 const m=A[j][1];let B=new Map();for(let [a,b] of m){let c=b&u;if(!B.has(c))B.set(c,a);}
 const opts=[...B].sort((a,b)=>pop(b[0])-pop(a[0]));
 for(let [b,a] of opts){choice[j]=[A[j][0],a];go(j+1,(u&~b)|(v&b),v&~b);}
}go(0,U,V);return {best,ans:fixed.concat(ans),nodes,H};
}

const tapes=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106]];
const prime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(i=>p%i);
const P=Array.from({length:200},(_,i)=>i+2).filter(prime);
const results=tapes.map(T=>{
 const o=optimize(T,2), W=o.ans.slice(), missing=[];
 for(const h of o.H){
  let d=2-o.ans.filter(([p,a])=>h%p===a).length;
  while(d-->0)missing.push(h);
 }
 if(missing.length!==o.best)throw Error("demand");
 const big=P.filter(p=>p>53);
 missing.forEach((h,i)=>W.push([big[i],h]));
 if(T.some(t=>W.some(([p,a])=>t/2%p===a)))throw Error("marked");
 if(o.H.some(h=>W.filter(([p,a])=>h%p===a).length<2))throw Error("hole");
 return [o.best,W.at(-1)[0]];
});
if(JSON.stringify(results)!=="[[18,139],[16,131],[16,131],[14,113],[20,151],[18,139]]")throw Error("cutoffs");
const T=tapes[5], W=[[3,2],[5,3],[7,3],[11,3],[13,10],[17,1],[19,9],[23,7],[29,15],[31,19],[37,2],[41,10],[43,24],[47,27],[53,26],[59,37],[61,21],[67,30],[71,34],[73,5],[79,3],[83,1],[89,5],[97,6],[101,6],[103,16]];
if(T.some(t=>W.some(([p,a])=>t%p===a)))throw Error("marked all parity");
let left=[];
for(let h=1;h<106;h++)if(!T.includes(h)){
 let d=(h%2?1:2)-W.filter(([p,a])=>h%p===a).length;
 while(d-->0)left.push(h);
}
const big=P.filter(p=>p>106);
left.forEach((h,i)=>W.push([big[i],h]));
if(left.length!==15||W.at(-1)[0]!==181)throw Error("parity certificate");
```

The [June strong-atom covering route](https://github.com/eliottcassidy2000/math/commit/58240a3f1373eedddb316a302d4477da893e93a5) separates genuinely shared congruence constraints from isolated residual choices; it does not itself imply any bound here. The [wheel erasure translation](https://github.com/eliottcassidy2000/math/blob/55098e4d84b397594d4ab3c3ce09b45acc288249/research/ramanujan-gilbreath-wheel-erasure-petersen-and-mixed-ranks.md) counts repeated witnesses in a free graph; here the geometry of the 106-span packet is fixed, and independence applies only after the cutoff for shared divisors. This remains a local congruence certificate for an interior window, not prime realization or the leading Gilbreath wall.
