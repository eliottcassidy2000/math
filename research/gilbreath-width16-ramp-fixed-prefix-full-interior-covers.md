# Full interior covers for two fixed width-16 ramp rows

The [eight width-16 ramp screen](https://github.com/eliottcassidy2000/math/blob/893e1b7008bc263a653aff587605eb500f82a7fc/research/ramanujan-gilbreath-width16-eight-ramp-wheel-routing-and-billion-sieve.md) found one start with all 17 prime endpoints, but it leaves 57 extra primes. Here two different CRT progressions guarantee **all interior positions are composite before any endpoint test**. Use the height-optimal shift c=1 and the one known endpoint-prime shift c=4. The cap-83 phases in the replay were chosen by a finite beam; optimality is over the later choices on these two specified rows, not over every prefix.

| Shift | Uncovered at 83 | First full divisor cap | First cap tolerating any one announced lost secondary prime |
|---:|---:|---:|---:|
|1|21|191|193|
|4|31|197|211|

Immediately before ordinary clearance the optimum covers 20 of 21 (at 181) and 30 of 31 (at 193), respectively. At c=4 cap 199 can still fail when any one of 97,101,103,157,163 is lost. Lost primes are announced **before** choosing the remaining residues, and never invalidate the fixed primes through 83.

## Exact reduction and endpoint scan

All legal secondary deletion groups on these residual sites have size at most two through cap 211. The [prime-colored matching reduction](https://github.com/eliottcassidy2000/math/blob/caf049637bceda8dd6e68a89c87968a99e813d8f/research/gilbreath-shift-thirty-cap83-lead-row-colored-pair-reserve.md) applies: enumerate disjoint two-site witness pairs with distinct prime labels, then use bipartite matching for the unused sites and primes. A site may use any legal bucket, even when it has a collateral hit. Each physical cover assigns unique witnesses in this way, and CRT conversely implements any selection.

The replay constructs one progression at each first cap, verifies every interior odd position has an assigned divisor, and checks endpoint coprimality through that cap. The 2^22 first representatives in each progression give **8,388,608 distinct starts** (their small-prime endpoint wheel classes are disjoint). Of these, 8,164 for c=1 and 10,107 for c=4 survive all endpoint sieves through 2011. Every survivor has a composite endpoint by the strong base-two test. Passing that test at a partial prefix is not a primality certificate. Thus this screen yields no consecutive-prime packet, but differs from a raw endpoint scan in that there are no uncontrolled interior primes.

## Exact replay (Node.js)
```js
function opt(R,Q,cap,omit=0){
 const rows=Q.filter(([p])=>p<=cap&&p!==omit),m=new Map(R.map((x,i)=>[x,1n<<BigInt(i)]));
 const D=rows.map(([p,g])=>[p,g.filter(([a])=>a.length===2).map(([a])=>[a,m.get(a[0])|m.get(a[1])])]).filter(([p,g])=>g.length).sort((a,b)=>a[1].length-b[1].length);
 if(rows.some(([p,g])=>g.some(([a])=>a.length>2)))throw Error("nonpair");
 let best=0,ans=[],calls=0;
 function dfs(i,B,w){
  calls++;if(best===R.length||rows.length+w.length+D.length-i<=best)return;
  if(i<D.length){const [p,g]=D[i];for(const [a,m] of g)if(!(B&m))dfs(i+1,B|m,[...w,[p,a]]);dfs(i+1,B,w);return;}
  const U=rows.filter(([p])=>!w.some(([q])=>p===q)),hit=new Map;
  function aug(x,S){for(const [p,g] of U){if(S.has(p)||!g.some(([a])=>a.includes(x)))continue;S.add(p);if(!hit.has(p)||aug(hit.get(p),S)){hit.set(p,x);return true}}return false}
  let n=2*w.length;for(const x of R)if(!(B&m.get(x))&&aug(x,new Set))n++;
  if(n>best){best=n;ans=w.concat([...hit].map(([p,x])=>[p,[x]]))}
 }
 dfs(0,0n,[]);return {best,ans,calls};
}
function crt(E,prefix,suffix){
 let n=1n,W=2n;const rows=[...prefix,...suffix.map(([p,a])=>[p,a[0]%p])];
 for(const [p,r] of rows){let q=BigInt(p),k=0n;while((n+W*k+2n*BigInt(r))%q)k++;n+=W*k;W*=q;}
 for(const [p] of rows)if(E.some(x=>(n+2n*BigInt(x))%BigInt(p)===0n))throw Error("endpoint hit");
 return [n,W];
}
function trial(E,cap,n,W,K){
 const B=new Uint8Array(K),P=[];for(let p=2;p<=2011;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 for(const p of P)if(p>cap){const q=BigInt(p),w=Number(W%q),a=Number(n%q);let inv=1;while(inv*w%p!==1)inv++;
  const D=new Set(E.map(x=>(p-(a+2*x)%p)%p*inv%p));for(const i of D)for(let j=i;j<K;j+=p)B[j]=1;
 }
 function strong(n){let d=n-1n,s=0,b=2n,x=1n;while(!(d&1n)){d>>=1n;s++}while(d){if(d&1n)x=x*b%n;b=b*b%n;d>>=1n;}if(x===1n||x===n-1n)return true;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;}
 let counts=Array(E.length+1).fill(0),hit=[];
 for(let j=0;j<K;j++)if(!B[j]){counts[0]++;const N=n+BigInt(j)*W;let k=0;while(k<E.length&&strong(N+2n*BigInt(E[k])))counts[++k]++;if(k===E.length)hit.push(String(N));}
 return {counts,hit};
}
const cases=[{"c":1,"cap":191,"prefix":[[3,2],[5,4],[7,4],[11,5],[13,9],[17,7],[19,13],[23,19],[29,5],[31,12],[37,31],[41,35],[43,30],[47,25],[53,37],[59,53],[61,40],[67,19],[71,33],[73,59],[79,52],[83,35]],"n":"216915055639922751172606252007549225763069510463861955963757849399567455597","W":"1030893141925860008499560888835674370998623848299590975192766715520279329390","counts":[8164,569,41,4,0,0,0,0,0,0,0,0,0,0,0,0,0,0]},{"c":4,"cap":197,"prefix":[[3,2],[5,1],[7,3],[11,2],[13,6],[17,3],[19,8],[23,18],[29,5],[31,7],[37,6],[41,1],[43,12],[47,33],[53,17],[59,28],[61,41],[67,53],[71,67],[73,48],[79,52],[83,10]],"n":"30302095409952851125983151687426129050049012397628820214437487833762258502391293","W":"39195588149163123383161804554421175259738677336198748467804183290796540382737190","counts":[10107,703,41,4,1,0,0,0,0,0,0,0,0,0,0,0,0,0]}];
function ck(b){if(!b)throw Error("certificate mismatch")}
const P=[];for(let p=3;p<=211;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
for(const {c,cap,prefix,n:ref,W:stride,counts} of cases){
 const E=Array.from({length:17},(_,k)=>c*k+k*(k-1)/2+(k===14?1:k===15?15:k===16?114:0));
 const T=Array.from({length:E.at(-1)-1},(_,i)=>i+1).filter(x=>!E.includes(x));
 const R=T.filter(x=>prefix.every(([p,r])=>x%p!==r));
 ck(prefix.map(a=>a[0]).join()===P.filter(p=>p<=83).join()&&prefix.every(([p,r])=>E.every(e=>e%p!==r)));
 const Q=P.filter(p=>p>83).map(p=>[p,Array.from({length:p},(_,r)=>[R.filter(x=>x%p===r),r]).filter(([S,r])=>S.length&&E.every(e=>e%p!==r))]);
 const prev=c===1?181:193, failCap=c===1?191:199,recover=c===1?193:211;
 ck(R.length===(c===1?21:31)&&opt(R,Q,prev).best===R.length-1);
 const ans=opt(R,Q,cap);ck(ans.best===R.length);
 function fail(p){return P.filter(q=>q>83&&q<=p&&opt(R,Q,p,q).best<R.length)}
 ck(fail(failCap).join()===(c===1?"89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191":"97,101,103,157,163"));
 ck(!fail(recover).length);
 const [n,W]=crt(E,prefix,ans.ans);ck(String(n)===ref&&String(W)===stride);
 ck([...prefix,...ans.ans].map(z=>z[0]).sort((a,b)=>a-b).join()===P.filter(p=>p<=cap).join());
 ck(T.every(x=>P.filter(p=>p<=cap).some(p=>(n+2n*BigInt(x))%BigInt(p)===0n)));
 const test=trial(E,cap,n,W,2**22);ck(test.counts.join()===counts.join()&&!test.hit.length);
}
console.log("verified");
```
