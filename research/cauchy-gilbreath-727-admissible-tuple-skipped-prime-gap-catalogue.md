# At q=727 the five-unit model has a prime tuple, but no actual output below the gap catalogue limit

**Consecutive primes.** For three positive half-gaps a,b,c, the normalized second-row entry is ||a-b|-|b-c||, at most max(a,b,c)-1. Thus an entry at least q under the cap q+5 forces one of the raw gaps to lie in [2q+2,2q+10]. For every integer 727<=q<=732 this interval is contained in [1456,1474]. The [original Oliveira e Silva–Herzog–Pardi exhaustive gap computation](https://sweet.ua.pt/tos/bib/4.12.html) and its [distinct-gap table](https://sweet.ua.pt/tos/gaps.html#top50) show that none of those sizes occurs with both prime endpoints below 4·10^18: the two largest distinct sizes in the range are 1476 and 1454. At q=727 in particular there is **not even one** such second-row output below this endpoint limit, as opposed to the all-wheel admissible ceiling of twelve. This is a consequence of the published finite computation, not a new sieve to that height or an infinite Gilbreath claim. In a window legitimately ending at or beyond the range limit, do not use the finite exclusion.

**The marked prime tuple without adjacency.** Using [Lagrange's complete marked search](https://github.com/eliottcassidy2000/math/blob/59da146be6e243a7093f4f668c903e7c078622e2/research/lagrange-gilbreath-five-unit-exact-multi-blocker-and-log-scale.md), there are ten oriented admissible words of thirteen raw gaps and two of fourteen. A new CRT/Fermat-rejection sweep through start 10^12 rejects every fourteen-gap word even as a tuple of nonconsecutive primes. Among the thirteen-gap words there is exactly one all-prime tuple. Its start is 56,143,326,191 and offsets are
```
0,1460,2922,2928,2936,4400,5862,5868,5876,7340,8802,8808,8816,10280
```
The very first marked gap contains the prime 56,143,326,221 at offset 30. Thus a full marked shape can pass every primality test at its marks and still fail adjacency in the first gap. The calculation separates the losses at three levels: admissible wheel pattern, marked tuple of primes, actual consecutive-prime window.

After the wheel through 197, across oriented words there were 830,038 candidate starts at length thirteen, 84,268 at length fourteen. For each start above 197, sieve rejection uses a proper small prime divisor; for the rest, a failed base-2 Fermat test is an exact compositeness witness. Any final Fermat survivor is checked by trial division. Since every actual block would require a literal tuple in the same marked positions, there is no converse inference from the wheel model. The conditional result via Dickson is untouched.

**Atlas and archives.** Use the staircase address/survival distinction: preserving the named positions is not preserving what happens between them. [October Pythagorean boundary inheritance](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/graph_pythagorean_20261018_inheritance.md) similarly distinguishes preserving marks from preserving adjacency. [The older minimum guard-period test](https://github.com/eliottcassidy2000/math/commit/bf1b79ee642a8a9630963d1a7179b726ad473c65) suggested checking the skipped sites as separate evidence, not assigning gap labels from endpoint primes. [The cap-nine height exclusion](https://github.com/eliottcassidy2000/math/commit/d6e83148e0ca60e666f482f1d98ad4a5d7685a3b) supplies the useful split between finite height and an unrestricted upper bound. No effect on the prime-2 wall.

**Replay** (CRT uses exact representable integer labels through 10^12 and modular powers use BigInt; the slow sweep may take several minutes):
```js
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
function full(q,B){
 const shores=new Set([1,2,3,4,5,q+1,q+2,q+3,q+4,q+5]),P=primes(B+1);
 const V=[...new Set([...shores].flatMap(a=>Array.from({length:9},(_,i)=>a+i-4)))].filter(a=>a>=1&&a<=q+5).sort((a,b)=>a-b);
 let best=[],count=0,draw=[];
 for(let r=0;r<=4;r++)for(let l of [0,1])for(const a of V){
  const visit=(w,S,ln,z)=>{
    if(P.some(p=>p<=S.length&&new Set(S.map(x=>x%p)).size===p))return;
    if(w.length>=3){count++;if(w.length>best.length){best=w;draw=[]};if(w.length===best.length)draw.push([r,w]);}
    if(w.length===B||w.length>1&&!shores.has(w.at(-1)))return;
    for(const b of V)if(Math.abs(w.at(-1)-b)===r+q*ln)visit([...w,b],[...S,z+2*b],1-ln,z+2*b);
  };visit([a],[0,2*a],l,2*a);
 }
 return {q,B,length:best.length,count,draw};
}

const lim=1e12,WP=primes(197),P0=WP.slice(0,11),PG=WP.slice(11);
function pow(a,n,m){let x=1n;a%=m;while(n){if(n&1n)x=x*a%m;a=a*a%m;n>>=1n;}return x}
function check(k){
 let rows=[];
 for(const [,w] of full(727,k).draw){
  let z=0;const S=[0,...w.map(a=>z+=2*a)];
  const masks=WP.map(p=>{const f=new Uint8Array(p);for(const t of S)f[(p-t%p)%p]=1;return f});
  const g=PG.map((p,i)=>[p,masks[i+P0.length]]);
  let wheel=0,surv=0,all=0,min=null,minFull=null;const partial=Array(S.length+1).fill(0);
  function coarse(r,M,pi){
   if(pi<P0.length){let p=P0[pi];const f=masks[pi];for(let j=0;j<p&&r+j*M<=lim;j++){const y=r+j*M;if(!f[y%p])coarse(y,M*p,pi+1)}return;}
   for(let y=r+(r<=197?M:0);y<=lim;y+=M){
    wheel++;let pass=true;for(const [p,f] of g)if(f[y%p]){pass=false;break;}if(!pass)continue;surv++;if(min===null||y<min)min=y;
    let j=0;for(const s of S){const N=BigInt(y+s);if(pow(2n,N-1n,N)!==1n)break;j++}
    partial[j]++;
    if(j===S.length){all++;if(minFull===null||y<minFull)minFull=y}
   }
  }
  coarse(0,1,0);
  const small=new Set(primes(197+S.at(-1)));for(let y=3;y<=197;y+=2){if(S.every(s=>small.has(y+s)))throw Error("exception");}
  rows.push({w,S,wheel,surv,all,min,minFull,partial});
 }
 return rows;
}
const summary=[13,14].map(check);console.log(summary.map(rr=>rr.map(r=>[r.wheel,r.surv,r.min,r.all,r.partial])));
const isPrime=n=>{if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>=2};
const C=summary[0].filter(r=>r.all);
if(C.length!==1||C[0].all!==1||C[0].minFull!==56143326191||
   C[0].S.some(s=>!isPrime(C[0].minFull+s))||!isPrime(C[0].minFull+30)||
   summary[1].some(r=>r.all))throw Error("tuple census");
```
