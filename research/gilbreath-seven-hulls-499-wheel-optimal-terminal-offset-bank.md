# Four early offsets are necessary and sufficient after the 499 sieve

Fix the seven exact placements and complete-hull bound 10^16 from the [previous exclusion](https://github.com/eliottcassidy2000/math/blob/4e4e28a1309beb319ad479434eb3ec1f158ad6be/research/gilbreath-seven-more-translated-modular-hull-placements-to-ten-quadrillion.md). Condition on passing every wanted-site divisibility test through 499, and consider starts above 499. A terminal read at physical offset d rejects when d is wanted in that placement and n+d fails strong base 2. A read at a hole gives no rejection even if the hole is composite. This tests an earlier **terminal certificate**, not an earlier fold-depth decision.

There are exactly 136 residual marked starts. The universal bank **0, 6, 14, 30** rejects all of them; it is the only minimum bank using just offsets wanted in **all seven** placements. Among arbitrary offsets, allowing an offset to be used only on placements containing it, the minimum is still four, attained by 116 banks. The smallest possible maximal offset is 30, even with no cardinality bound. For comparison, position 30 is only the fifth wanted point in the first window.

| Width / hull / translation | After 499 | First rejected at 0 | At 6 | At 14 | At 30 | Minimum reads if placement known |
|---|---:|---:|---:|---:|---:|---:|
|13 / 756 / B+510 class|43|29|11|1|2|2|
|13 / 776 / B+510 class|54|39|10|4|1|2|
|13 / 776 / A+480 class|35|26|5|2|2|2|
|15 / 1286 / A+990 class|0|0|0|0|0|0|
|15 / 1290 / A+990 class|2|2|0|0|0|1|
|15 / 1242 / B+690 class|2|1|0|1|0|1|
|15 / 1254 / B+690 class|0|0|0|0|0|0|

The bank replaces everything **after** the 499 sieve in this finite exclusion; it does not license deleting wanted-site requirements from that sieve. A strong-base-2 failure is a compositeness certificate. Counts and optimality are for this specific read primitive; a passing report need not certify primality. Starts up to 499 are handled separately by exact trial division, not by eliminating a wanted prime divisible by itself.

## Exact replay

The packed progression sieve is adapted from [the two-free-tail audit](https://github.com/eliottcassidy2000/math/blob/7ac003023a3425889c95d08a5c4eb23afa48d028/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md). Following the [addressed first-hit mask atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/first-hit-comparison-mask-intersection.md), preserve a whole rejection mask per physical offset. This is the row-cover rather than pair-separation version. [Branch-local first-owner guards](https://github.com/eliottcassidy2000/math/blob/c9863b5ea40608c0d3f89114492aa739c1cbeaf5/05-knowledge/results/erdos25_variable_depth_first_owner_guards_erdos_20261213.md) motivate counting the first rejecting site separately from its full support, while the [common Witt blocker cut](https://github.com/eliottcassidy2000/absolute-shtuka/blob/90aefdfd8bf87839bd13dfabb0a72fc36fde62b6/notes/witt-prime-selection-height-budget-and-robust-entropy-routing.md) motivates distinguishing one bank for all inputs from separately optimized banks. The [Collatz first-hit/first-meeting theorem](https://github.com/eliottcassidy2000/math/blob/e4935d69668d2c99367cab4bb079fd5cff9bd398/research/collatz-first-hit-and-disjoint-late-table-joins.md) provides the analogous address distinction, not a numerical transfer.

The program enumerates eligible residues modulo 37#, packs the next six sieve primes into masks, then checks all other primes through 499 on survivors. For each wanted offset its set of rejected marked starts is a BigInt bitset. Exhaust increasing cardinalities and prune a partial bank only when the entire remaining suffix still cannot cover. No minimum cover contains a redundant offset. Maximal offset is optimized separately by taking the first full prefix of the sorted offset list. Run with Node.

```js
function primes(N){const a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1;}return p;}
function run(T,L,cap=2000, wheel=41){
 const P=primes(cap),f=p=>{const a=new Uint8Array(p);for(const d of T)a[(p-d%p)%p]=1;return a;};
 let C=[0],M=1;
 for(const p of P){if(p>wheel)break;const G=[],q=f(p);for(const c of C)for(let j=0;j<p;j++){const x=c+M*j;if(!q[x%p])G.push(x);}C=G;M*=p;}
 const pp=P.filter(p=>p>wheel),jchar=pp.map(p=>{let q=1;while(q*(M%p)%p!==1)q++;return q;});
 const tables=pp.map((p,i)=>{const a=new Uint8Array(p);for(const d of T)a[((p-d%p)%p)*jchar[i]%p]=1;return a;});
 const warm=6, bits=tables.slice(0,warm).map((a,i)=>{const p=pp[i];return Int32Array.from({length:p},(_,s)=>{let u=0;for(let j=0;j<32;j++)if(a[(s+j)%p])u|=1<<j;return u;});});
 const shifts=new Int16Array(pp.length);let tested=0,k0passed=0,left=[];const BM=BigInt(M);
 for(const c of C){if(BigInt(c)>L)continue;
  const hi=Number((L-BigInt(c))/BM),min=c<=cap?1:0;
  tested+=hi+1-min;
  for(let i=0;i<pp.length;i++)shifts[i]=(c%pp[i])*jchar[i]%pp[i];
  const pos=Array.from(shifts.slice(0,warm));
  for(let j=0;j<=hi;j+=32){
   let bad=0;for(let i=0;i<warm;i++){bad|=bits[i][pos[i]];let u=pos[i]+32;pos[i]=u>=pp[i]?u-pp[i]:u;}
   let good=~bad;if(j+31>hi)good&=0xffffffff>>>(31-hi+j);if(j===0&&min)good&=~1;
   while(good){const bit=good&-good,u=j+31-Math.clz32(bit);good^=bit;k0passed++;
    let i=warm;for(;i<pp.length;i++){let h=u%pp[i]+shifts[i];if(h>=pp[i])h-=pp[i];if(tables[i][h])break;}
    if(i===pp.length)left.push((BigInt(c)+BM*BigInt(u)).toString());
   }
  }
 }
 return {wheel,phases:C.length,tested,k0passed,left};
}

function strong2(n) { if(n<3n || n%2n===0n)return n===2n; let d=n-1n,k=0;while(d%2n===0n){d/=2n;++k;}let a=2n,b=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)b=b*a%n;if(b===1n||b===n-1n)return true;for(let i=1;i<k;i++){b=b*b%n;if(b===n-1n)return true;}return false; }
function solve(T,R) { const total=R.reduce((a,rr)=>a+rr.length,0), all=(1n<<BigInt(total))-1n, masks=new Map();let j=0;for(let i=0;i<T.length;i++){for(const n of R[i]){for(const d of T[i])if(!strong2(BigInt(n)+BigInt(d)))masks.set(d,(masks.get(d)??0n)|(1n<<BigInt(j)));++j;}}const D=[...masks.keys()].sort((a,b)=>a-b);for(let k=0;k<=12;k++){let count=0,first=null,best=null;function go(j,s,v){if(s.length===k){if(v===all){++count;first??=s;if(!best||s.at(-1)<best.at(-1))best=s;}return;}if((v|tails[j])!==all)return;for(let i=j;i<=D.length-(k-s.length);i++){const vv=v|masks.get(D[i]);if(vv!==v)go(i+1,[...s,D[i]],vv);}}const tails=Array(D.length+1).fill(0n);for(let j=D.length-1;j>=0;--j)tails[j]=tails[j+1]|masks.get(D[j]);go(0,[],0n);if(count)return {k,count,first,best,earliest:D.findLast(d=>{let pref=0n;for(const x of D){if(x>=d)break;pref|=masks.get(x);}return pref!==all;})};}throw Error("no cover within budget");}
const T=[["width13-hull756-61-3-B",[0,2,6,14,30,152,156,164,180,212,216,224,240,246],[510,512,516,524,540,572,576,584,600,722,726,734,750,756]],["width13-hull776-61-13-B",[0,2,6,14,30,152,156,164,180,212,216,224,240,266],[510,512,516,524,540,572,576,584,600,722,726,734,750,776]],["width13-hull776-61-28-A",[0,2,6,14,30,62,66,74,90,212,216,224,240,296],[480,482,486,494,510,632,636,644,660,692,696,704,720,776]],["width15-hull1286-47-10-A",[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,296],[990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1286]],["width15-hull1290-47-12-A",[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,300],[990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1290]],["width15-hull1242-182-3-B",[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,552],[690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1242]],["width15-hull1254-182-9-B",[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,564],[690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1254]]];
const r=T.map(([name,a,b])=>run([...a,...b],10n**16n-BigInt(b.at(-1)),499,37).left);
const wanted=T.map(([name,a,b])=>[...a,...b]);
function small(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
for(const t of wanted)for(let n=1;n<=499;n++)if(t.every(d=>small(n+d)))throw Error("small exception");
if(r.map(x=>x.length).join()!=="43,54,35,0,2,2,0")throw Error("counts");
const common=wanted[0].filter(d=>wanted.every(t=>t.includes(d)));
const u=solve(wanted,r), v=solve(wanted.map(()=>common),r);
if(u.k!==4||u.count!==116||u.best.join()!=="0,6,14,30"||u.earliest!==30||v.k!==4||v.count!==1||v.first.join()!=="0,6,14,30")throw Error("bank");
for(let i=0;i<T.length;i++) {
 let left=r[i], c=[];
 for(const d of [0,6,14,30]){const next=left.filter(n=>!wanted[i].includes(d)||strong2(BigInt(n)+BigInt(d)));c.push(left.length-next.length);left=next;}
 if(left.length)throw Error("row");
 console.log(T[i][0],r[i].length,c,solve([wanted[i]],[r[i]]));
}
console.log(u,v);
```
