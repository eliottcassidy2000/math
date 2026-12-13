# A203069: the next double miss, and the two leading obstructions

In [Gauss's double-blind certificate](https://github.com/eliottcassidy2000/math/tree/ace9c00f3bf1a547878c930ae00ec1b4d670e61f/research/a203069_double_blind_prime_constellation_20261213), every pair of consecutive unread primes has center p≡47 mod 210 and offsets p+6,p+12. It forces the eleven prime offsets
```
B = {-30,-28,-24,-18,-16,-10,-6,-4,0,6,12}.
```
These are *consecutive* primes whenever B translates to primes: in the interval [−30,12] they are exactly the slots surviving the 2,3,5,7 wheel at p≡47. The new result is that the **second** double miss, after (53,59), is **(1,116,452,663, 1,116,452,669)**. There is also an **exact** formula in prime-tuple counts.

## A finite collar that does not require isolation

For sufficiently large p with B prime, both p−36 and p−34 composite suffice for the double miss, irrespective of any other primes. If p−34 is prime, the double miss is impossible, again without isolation. The suffix test below uses Gauss's entire reachable state graph, starting at every state with the appropriate residue clock. It assigns each evicted stamp one of three mutually exclusive labels: composite (including a composite never queried), queried prime, or unqueried prime. In the latter case the new unread-prime age is 0; no other transition produces that value. Starting at offset −38, constrain the two exterior sites to be composite and the B interval to have its exact wheel word. Every continuation ends with both targets unread. Starting at −46, constrain p−34 to be prime while leaving all other exterior sites free; no continuation misses either target. Starting at −46 is enough for this converse, and is after the exact seed when p≥55.

The CRT wheel at 11 and 13 leaves nine possible centers modulo 30,030:
```
47,4247,5927,6977,8237,15167,25037,27347,27767.
```
Trial division on these progressions, with further modular prefilters, finds just p=47 and p=1,116,452,657 up to the latter. At that second center both preceding sites are composite, so the suffix certificate guarantees the two misses in the true walk. The small first center is the already verified prefix witness. The progression filter is exact since every needed prime is at least 17 in this search; the extra filters are used only when the smallest tuple element exceeds their modulus.

## The modular obstruction makes the tuple formula exact

Write N(A;X) for the number of p≤X with all p+a prime for a∈A. Write D(X) for the number of double-miss centers p≤X. Then
```
D(X) = N(B;X) − N(B∪{-36};X) − N(B∪{-34};X)
       + N(B∪{-36,-34};X) + 1_(X≥47).
```
There is no analytic remainder. For a translate with p≥257, if p−34 is prime then the suffix test above excludes the double miss. If p−34 is composite but p−36 is prime, a double miss forces **six further earlier primes**, at offsets −66, −64, −60, −58, −48, and −46. To certify necessity, start the reachable graph at the eviction of p−80 and require p−36 prime, p−34 composite, the exact B word, and both final evictions unqueried prime. For each of the six offsets in turn impose that it is composite; the final state set is empty every time. The resulting forced eighteen offsets cover **all thirteen classes modulo 13**, yet the first possible prime in this pattern is p−66>13. This rules out every such revival in the true prime feed. The small center p=47 is the exact prefix double miss and has both extra sites prime (11 and 13), hence the +1. Every center with B prime from p≥39 is congruent to 47 modulo 210 by the wheel, and trial division excludes p<39.

For comparison, the independent local-expansion calculation below gives the same inclusion-exclusion with an O(X/log^14 X) remainder even before the obstruction is used. In particular among isolated single contaminations it is exactly the two left extensions −36 and −34 that make *both* targets queried. No other mixed pair coefficient survives; the unique pair coefficient is +1, the overlap of those two exclusions. All four tuples in the formula are admissible: the replay tests the wheel and the primes 11 and 13, and a set of at most 13 cannot cover a larger prime modulus.

For the proof, restrict to centers with B prime. In [p−288,p+288], call a prime outside B an extra. With zero, one, or two extras, compare the actual walk with a synthetic feed that retains just those listed blockers near p. The 258-wide left interval before p−30 contains a prime-free gap of length at least 86 between its endpoints and at most two extra blockers. The [width-eight reset](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md) synchronizes both feeds within that gap, with the small window collars left over. The synthetic feed can be built with the true initial prefix and then no blockers up to the left boundary, so it satisfies the same width certificate and starts naturally before its listed blockers. No stamp after the right boundary can affect the outcomes: for a target s≤p+12 the last possible query step is floor((s+17)/2), whose maximum possible sum is s+32 or less. Therefore local replay suffices. With at most two extras it gives exactly the indicator that both p−36 and p−34 are composite.

The discarded centers have at least three distinct extra primes at fixed offsets in the bounded window. The [Selberg upper sieve, Green–Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5), summed over the finitely many triples of extra offsets, gives O(X/log^14 X) for the local calculation. All assertions here are unconditional. Neither the finite second witness nor the expansions imply that double misses recur infinitely often.

## Replay A: edge-labeled suffix certificate and second occurrence

The initial reachability code is Gauss's pinned replay with an extra eviction label per transition; the suffix constraints and CRT search are added below.

```js
function certify(P=105, N=13){
  const used=new Set([1]),a=[0,1],facts=new Map();
  const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
  for(let n=2;n<N;n++){
    for(let v=n%2?1:2;;v+=2) {
      if(used.has(v))continue;
      const s=a[n-1]+v, yes=!prime(s); facts.set(s,yes);
      if(yes){a[n]=v;used.add(v);break;}
    }
    if(Math.abs(a[n]-n)>8 || Math.abs(a[n]-a[n-1])>11)throw Error("bad seed");
  }
  for(let v=1;v<N-8;v++)if(!used.has(v))throw Error("old hole in seed");
  let occ=0, pr=0, co=0;
  for(let j=0;j<17;j++){
    if(used.has(N-8+j)) occ|=1<<j;
    const f=facts.get(2*N-17+2*j);
    if(f===true)co|=1<<j;
    if(f===false)pr|=1<<j;
  }
  let run=0,best=0,argRun=null,age=-1; const cap=16, spans=new Set(), patterns=new Set(), residues=new Set();let hit=-1;
  for(let s=3;s<2*N-17;s+=2){run=facts.has(s)?0:run+1;best=Math.max(best,run);if(prime(s)){if(facts.has(s)){age=-1;hit=0}else{if(age>=0)spans.add(2*(age+1));age=0}}else if(age>=0)age=Math.min(cap,age+1)}
  const seed=[N%P,occ,(a[N-1]-(N-1)+8)/2,pr,co,run,age,hit];
  const queue=[seed],seen=new Map([[seed.join(','),0]]),pred=[[]],edges=[],targets=new Set(); let maxHoles=0,arg=null;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  for(let p=0;p<queue.length;p++){
    let [n,occ,u,pr,co,run,age,hit]=queue[p], mustStop=false; edges[p]=[];
    for(let j=0;j<9;j++){
      if(occ&(1<<(2*j))) continue;
      const bit=1<<(u+j);
      if(pr&bit) continue;
      const forced=(co&bit)||gcd(2*n-17+2*(u+j),P)>1;
      const filled=occ|(1<<(2*j));
      const holes=Array.from({length:9},(_,i)=>i).filter(i=>!(filled>>i&1)).length;if(holes>maxHoles){maxHoles=holes;arg=[queue[p],j];}if(!(filled&1))return {failure:"old hole", state:queue[p], j};
      if(Math.abs(1+2*(j-u))>11)return {failure:"large jump", state:queue[p], j};
      const nr=(pr|co|bit)&1?0:run+1;
      if(nr>best){best=nr;argRun=[queue[p],j]}
      if(best>12)throw Error('no finite witness '+argRun);
      let ages=(pr&1)?[-1]:[age<0?-1:Math.min(cap,age+1)];const nh=(pr&1)?0:hit<0?-1:Math.min(cap,hit+1);
      if(!((pr|co|bit)&1)&&gcd(2*n-17,P)===1){
       if(age===cap)throw Error('long range '+JSON.stringify(queue[p]));
       if(age>=0){spans.add(2*(age+1));patterns.add((hit===cap||hit<0?'other':2*(hit-age))+','+2*(age+1));residues.add((2*n-17-12+2*P)%(2*P));targets.add(p);}
       ages.push(0);
      }
      for(const na of ages){
       const next=[(n+1)%P,filled>>1,j,pr>>1,(co|bit)>>1,nr,na,nh], key=next.join(",");
       if(!seen.has(key)){seen.set(key,queue.length);queue.push(next);pred.push([]);}pred[seen.get(key)].push([p,(pr&1)?1:0]);edges[p].push([seen.get(key),(pr&1)?1:na===0?2:0]);
      }
      if(forced){mustStop=true;break;}
      pr|=bit;
    }
    if(!mustStop)return {failure:"escaped window",state:queue[p]};
  }
const back=[],distinct=new Map();let prev=targets;
  for(let d=1;d<=21;d++){
    let nxt=new Set(),pos=false,neg=false;
    for(const v of prev)for(const [u,y] of pred[v]){nxt.add(u);if(y)pos=true;else neg=true;}
    back.push([d,12-2*d,nxt.size,pos&&!neg?1:!pos&&neg?0:-1,nxt.has(0)]);
    if(!nxt.size)break;
    const key=[...nxt].sort((a,b)=>a-b).join(',');
    if(distinct.has(key)){back.push(['cycle',distinct.get(key),d]);break;}
    distinct.set(key,d);prev=nxt;
  }
  return {queue,edges,states:queue.length,best,argRun,seed,spans:[...spans].sort((a,b)=>a-b),residues:[...residues].sort((a,b)=>a-b),patterns:[...patterns].sort(),targets:[...targets],back};
}
function witnesses(N=40){
 const q=new Uint8Array(3*N+100), used=new Uint8Array(2*N+10),seen=new Uint8Array(3*N+100),last=[2,3];
 q[0]=q[1]=1;for(let p=2;p*p<q.length;p++)if(!q[p])for(let j=p*p;j<q.length;j+=p)q[j]=1;
 let prev=1;used[1]=1;
 for(let i=2;i<=N;i++){
  let p=i&1;
  for(let j=last[p];;j+=2){if(used[j])continue;const s=prev+j;if(s>=q.length)throw Error('sieve range');
   seen[s]=1;if(!q[s])continue;
   used[j]=1;prev=j;while(used[last[p]])last[p]+=2;break;}
 }
 let previousPrime=null, missedStamps=null, missedPrimes=null;
 for(let s=3;s<2*N-15;s+=2){
  if(!seen[s]&&!seen[s-2]&&s>3&&!missedStamps)missedStamps=[s-2,s];
  if(!q[s]){
   if(!seen[s]&&previousPrime!==null&&!seen[previousPrime]&&!missedPrimes)missedPrimes=[previousPrime,s];
   previousPrime=s;
  }
 }
 return {missedStamps,missedPrimes};
}


const localB=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12],{queue,edges}=certify(), wheel=x=>[3,5,7].every(q=>x%q);
function test(lo){
 let start=((47+lo+17)/2+1050)%105, S=new Map(queue.flatMap((x,i)=>x[0]===start?[[i,new Set([0])]]:[])),n=0;
 const vars=[];
 for(let t=lo;t<=12;t+=2){
  let R=new Map(), free=t<-30&&wheel(47+t); const tag=2**n;
  if(free){vars.push(t);n++}
  for(let [i,s] of S)for(let [j,k] of edges[i])if(free||localB.includes(t)===(k!==0)){
   if(!R.has(j))R.set(j,new Set());
   for(let m of s)R.get(j).add(m+(free&&k!==0?tag*4:0)+(k===2?(t===6?1:t===12?2:0):0));
  }S=R;
 }
 const out=Array.from({length:2**n},()=>new Set());
 for(let m of new Set([...S.values()].flatMap(s=>[...s])))out[m>>2].add(m&3);
 return {lo,vars,amb:out.filter(s=>s.size!==1).length,yes:out.flatMap((s,i)=>s.has(3)?[i]:[]),out:out.map(s=>[...s].join(''))};
}

const a=test(-38),b=test(-46);
if(a.out[0]!=="3"||b.out[4]!=="0"||b.out[5]!=="0"||b.out[6]!=="0"||b.out[7]!=="0")throw Error({a,b});

const modp=(n,p)=>(n%p+p)%p;
const classes=Array.from({length:143},(_,i)=>47+210*i).filter(p=>[11,13].every(q=>localB.every(b=>modp(p+b,q))));
if(classes.join()!=="47,4247,5927,6977,8237,15167,25037,27347,27767")throw Error(classes);
const sieve=new Uint8Array(100001),primes=[];
for(let i=2;i<sieve.length;i++)if(!sieve[i]){primes.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1}
function prime(n){if(n<2)return false;for(const q of primes){if(q*q>n)return true;if(n%q===0)return n===q}return true}
const masks=primes.filter(q=>q>=17&&q<=97).map(q=>[q,Array.from({length:q},(_,r)=>localB.every(b=>modp(r+b,q)!==0))]);
const found=[];
for(let start=0;start<=1116452657;start+=30030)
 outer:for(const r of classes){
  const p=start+r;if(p>1116452657)break;
  for(const [q,ok] of masks)if(p-30>q&&!ok[p%q])continue outer;
  if(localB.every(b=>prime(p+b)))found.push(p);
 }
if(found.join()!=="47,1116452657"||prime(found[1]-36)||prime(found[1]-34))throw Error(found);

function revival(ban) {
 const lo=-80,start=((47+lo+17)/2+1050)%105;
 let S=new Set(queue.map((x,i)=>x[0]===start?i:-1).filter(i=>i>=0));
 for(let t=lo;t<=12;t+=2){
  const R=new Set();
  for(const i of S)for(const [j,k] of edges[i]){
   if(t===ban&&k!==0)continue;
   if(t===6||t===12){if(k!==2)continue;}
   else if(t>=-36&&(localB.includes(t)||t===-36)!==(k!==0))continue;
   R.add(j);
  }S=R;
 }
 return S.size;
}
const earlier=[-66,-64,-60,-58,-48,-46];
if(!revival()||earlier.some(t=>revival(t)))throw Error("revival flags");
const forced=[...localB,-36,...earlier];
if(new Set(forced.map(t=>modp(t,13))).size!==13)throw Error("13-obstruction");
for(let p=1;p<39;p++)if(localB.every(b=>prime(p+b)))throw Error("small tuple");

console.log({found,nextUnreadPrimes:[found[1]+6,found[1]+12]});

```

## Replay B: all single and double contaminations

```js

const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const mod=(x,p)=>(x%p+p)%p;
const slots=Array.from({length:289},(_,i)=>2*i-288).filter(t=>!B.includes(t)&&[3,5,7].every(q=>mod(47+t,q)!==0));
function P(A){
 const base=A[0], last=A.at(-1),blocked=new Set(A.map(a=>a-base));
 const used=new Uint8Array(last-base+250),seen=new Set();
 let x=-1;const end=(last-base)/2+40,mins=[0,1];for(let i=0;i<=end;i++)for(let y=mins[i&1];;y+=2)if(!used[y]){
   const s=x+y+1;seen.add(s+base);if(!blocked.has(s)){used[y]=1;x=y;while(used[mins[i&1]])mins[i&1]+=2;break}
 }
 if(x!==end||mins[(end+1)&1]!==end+1||mins[end&1]!==end+2||Math.max(...seen)!==base+2*end)throw Error(A);
 return +(!seen.has(6)&&!seen.has(12));
}
function audit(){
 const calc=S=>P([...B,...S].sort((a,b)=>a-b)), ok=S=>[11,13].every(p=>new Set([...B,...S].map(x=>mod(x,p))).size<p);
 const s0=calc([]);const singles=slots.map(t=>calc([t])-s0);
 const pairs=[],raw=[];
 for(let j=0;j<slots.length;j++)for(let i=0;i<j;i++){
  const L=[slots[i],slots[j]],v=calc(L)-s0-singles[i]-singles[j];
  if(v){raw.push([...L,v]);if(ok(L))pairs.push([...L,v]);}
 }
 return {s0,s:slots.filter((_,i)=>singles[i]).map((t)=>[t,calc([t])-s0,ok([t])]),pairs,raw};
}
const seen=audit();
const expected={s0:1,s:[[-36,-1,true],[-34,-1,true]],pairs:[[-36,-34,1]],raw:[[-36,-34,1]]};
if(JSON.stringify(seen)!==JSON.stringify(expected))throw Error(seen);

```
