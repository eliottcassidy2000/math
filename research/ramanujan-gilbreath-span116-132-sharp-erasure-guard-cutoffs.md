# Three- and four-bit first-drop tapes: sharp erasure guard cutoffs

The [actual span-116 census](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md) supplies ten verified starts on three marked shapes. The [clean-guard replay](https://github.com/eliottcassidy2000/math/blob/6e4cf4a70892e883a6b071d5c3abcb9815624868/research/gilbreath-simultaneous-odd-unit-carrier-and-span116-guards.md) shows that the cheapest clean guard height is not at the earliest start. What happens when a whole prime report can be erased?

* If the start is free and parity is trusted, **167** is the exact largest prime needed for every one of the three span-116 shapes to survive one erased odd guard. For the unique span-132 minimizing shape, the exact answer is **227**.
* If the start is fixed to one of the ten actual span-116 starts, the ordering depends on even whether parity can fail. When every prime is erasable, the best of the ten is the earliest start, with cutoff 8,413,245,313,103. When parity is trusted, the best is 41,504,695,464,041, with cutoff 680,404,843,673.

The freely chosen residue class need not contain any new prime window. The earliest start and the cutoff comparisons are interior statements, not about the prime-2 leading column.

## Fixed starts: the second distinct divisor is the exact charge

A hole survives any one erased guard iff at least two distinct prime divisors are checked (only odd-valued holes matter if parity is trusted). With a bound on the largest guard and no limit on guard count, the exact cutoff is therefore the maximum second distinct prime factor over the relevant holes. This is sharp by the single forcing hole and sufficient by checking all factors up to the cutoff. Repeated powers of a prime cannot substitute for a second report. All relevant holes have two distinct factors in these ten intervals. The largest charge in each column is attained at the named offset.

| Start | Offset, all primes | Cutoff, all primes | Offset, parity trusted | Cutoff, parity trusted |
|--:|--:|--:|--:|--:|
| 16826490626111 | 95 | 8413245313103 | 82 | 1869610069577 |
| 19095913054601 | 53 | 9547956527327 | 22 | 6365304351541 |
| 23140858919561 | 53 | 11570429459807 | 88 | 7713619639883 |
| 27622862557001 | 76 | 9207620852359 | 76 | 9207620852359 |
| 37731534065831 | 71 | 18865767032951 | 84 | 7546306813183 |
| 40155994030331 | 111 | 20077997015221 | 112 | 13385331343481 |
| 41504695464041 | 53 | 20752347732047 | 12 | 680404843673 |
| 42409612853081 | 113 | 21204806426597 | 88 | 14136537617723 |
| 48366667156421 | 105 | 24183333578263 | 28 | 16122222385483 |
| 51859201762751 | 75 | 25929600881413 | 106 | 17286400587619 |

For the parity-trusted winner the forcing hole is 41,504,695,464,053 = 61 × 680,404,843,673. For the earliest start when parity may fail it is 16,826,490,626,206 = 2 × 8,413,245,313,103. Thus a huge fixed-phase guard can be forced by one ordinary semiprime even though the free CRT wheel is small.

## Free start: all three span-116 shapes need the same residual count

Use the [shared-core demand argument for span 106](https://github.com/eliottcassidy2000/math/blob/c95c5ea1bac00c2dccad89dc0596c86d07b6c53c/research/ramanujan-gilbreath-span106-sharp-erasure-preblocking-wheel.md). In half-offsets h, an odd guard covers one residue of h, disjoint from marked h. Through primes at most half the span, take one such mask per prime; above that cutoff each prime can cover any one target hole but never two. Optimize the exact remaining double-cover demand over the shared prime masks. In the three span-116 shapes it is 23 in every case, and for span 132 it is 31. The 23rd prime above 58 is 167, and the 31st prime above 66 is 227. Assign those smallest available singleton primes to the deficits, then apply CRT with odd start. Marked values are coprime to every chosen guard and even-valued holes are certified by parity. Larger starts in the progression force all holes composite even after the allowed erasure.

## Exact replay

The first part factors every integer in each source interval by ordinary trial division, preserving the list of distinct factors, and checks the prime-offset set. The second gives the minimum residual demands and verifies the resulting double covers; separately imposing the CRT residues n≡−2h mod p realizes them simultaneously.

```js
const witnesses=[{"n":16826490626111,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":19095913054601,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":23140858919561,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":27622862557001,"id":8,"v":[0,6,18,32,50,56,60,66,78,108,110,116]},{"n":37731534065831,"id":6,"v":[0,2,12,48,50,56,60,62,72,92,110,116]},{"n":40155994030331,"id":6,"v":[0,2,12,48,50,56,60,62,72,92,110,116]},{"n":41504695464041,"id":8,"v":[0,6,18,32,50,56,60,66,78,108,110,116]},{"n":42409612853081,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":48366667156421,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]},{"n":51859201762751,"id":7,"v":[0,6,18,48,50,56,60,66,78,92,110,116]}];
const max=Math.floor(Math.sqrt(Math.max(...witnesses.map(w=>w.n))+116)), S=new Uint8Array(max+1), P=[];
for(let p=2;p<=max;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=max;j+=p)S[j]=1;}
function fac(n){let z=n,a=[];for(const p of P){if(p*p>z)break;if(z%p===0){a.push(p);while(z%p===0)z/=p;}}if(z>1)a.push(z);return a;}
let obs=[],odd=[];
for(const {n,v} of witnesses){
 const F=Array.from({length:117},(_,i)=>fac(n+i));
 if(F.flatMap((a,i)=>a.length===1&&a[0]===n+i?[i]:[]).join()!==v.join())throw Error("prime offsets");
 for(const [par,R] of [[0,obs],[1,odd]]){
  let a=F.flatMap((F,i)=>v.includes(i)||(par&&i%2)?[]:[[i,F[1]??Infinity]]).sort((a,b)=>b[1]-a[1]);
  R.push([n,...a[0]]);
 }
}
if(JSON.stringify(obs)!=="[[16826490626111,95,8413245313103],[19095913054601,53,9547956527327],[23140858919561,53,11570429459807],[27622862557001,76,9207620852359],[37731534065831,71,18865767032951],[40155994030331,111,20077997015221],[41504695464041,53,20752347732047],[42409612853081,113,21204806426597],[48366667156421,105,24183333578263],[51859201762751,75,25929600881413]]"||JSON.stringify(odd)!=="[[16826490626111,82,1869610069577],[19095913054601,22,6365304351541],[23140858919561,88,7713619639883],[27622862557001,76,9207620852359],[37731534065831,84,7546306813183],[40155994030331,112,13385331343481],[41504695464041,12,680404843673],[42409612853081,88,14136537617723],[48366667156421,28,16122222385483],[51859201762751,106,17286400587619]]")throw Error("actual guard cutoffs");

function optimize(T,d){
const H=Array.from({length:T.at(-1)/2-1},(_,i)=>i+1).filter(x=>!T.includes(2*x));
const ps=Array.from({length:T.at(-1)/2-2},(_,i)=>i+3).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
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


const shapes=[...new Map(witnesses.map(w=>[w.id,w.v])).entries(),[9,[0,2,6,18,62,66,68,72,116,128,132]]];
const free=shapes.map(([id,T])=>{
 const o=optimize(T,2), W=o.ans.slice(), missing=[];
 for(const h of o.H){
  let d=2-W.filter(([p,a])=>h%p===a).length;
  while(d-->0)missing.push(h);
 }
 if(missing.length!==o.best)throw Error("demand");
 const big=P.filter(p=>p>T.at(-1)/2);
 missing.forEach((h,i)=>W.push([big[i],h]));
 if(T.some(t=>W.some(([p,a])=>t/2%p===a))||o.H.some(h=>W.filter(([p,a])=>h%p===a).length<2))throw Error("cover");
 return [id,T.at(-1),o.best,W.at(-1)[0]];
});
if(JSON.stringify(free)!=="[[7,116,23,167],[8,116,23,167],[6,116,23,167],[9,132,31,227]]")throw Error("free guard cutoffs");
```

The [June strong-atom covering archive](https://github.com/eliottcassidy2000/math/commit/58240a3f1373eedddb316a302d4477da893e93a5) isolates shared congruence tests from residual covering choices. Here they separate completely after the physical span threshold, whereas the fixed actual phase has no such freedom. The guard cutoffs are not comparisons of the probability that marked values are prime.
