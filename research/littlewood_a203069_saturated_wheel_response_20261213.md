# A203069: the saturated wheel, and its response to rare deletions

In the [Bernoulli 3,5,7 wheel](https://github.com/eliottcassidy2000/math/blob/ef411b71d0964046270c71845892d9e345cebb3d/research/a203069_periodic_bernoulli_wheel_rational_blindness_20261213.md), eligible odd sums independently block with probability p. Let H count missed blockers and U count all missed odd sums, per odd site. The opposite endpoint from the dilute Poisson limit is also explicit. Write ε=1−p. Then, as ε tends to zero,
```
105 D_H(1−ε) = 12 − 24ε + 78ε² + O(ε³),
105 D_U(1−ε) = 18 + 10ε − 78ε² + O(ε³).
```
At saturation the deterministic walk has one compatible 105-phase cycle, with 12 missed blockers and 18 missed sums in a period. **Removing a small fraction of blockers increases the total number of sums the walk misses**, even though it decreases the missed blocker count. In particular D_U attains a global maximum in the interior of [0,1]: D_U(0)=0 and values just below p=1 exceed D_U(1). This is a result about abstract wheel inputs and not a prime-tuple prediction.

## Synchronization and exact response

Reuse [Cauchy's width-eight certificate](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md). A phase state stores used labels, the preceding displacement, blocker bits for the 17 odd sums in the live window, and tested flags. When the oldest sum retires, the corresponding reward is final. Phase 13 has 55 reachable states in the query certificate, which stores queried statuses and leaves all other bits unknown. If unknown and newly admitted eligible bits block, each of those 55 states reaches the same augmented state after one full period. The same state returns to itself and emits counts (12,18) over the period. An arbitrary presampled state is reset after at most two full aligned periods of saturated admissions: the first clears its previous input buffer, and the second starts from one of the 55 states with saturated unknowns. The exact initial prefix does not affect the limit.

For a finite set of admitted deletions, compare both accumulated rewards with the clean periodic orbit, starting before the deletions from that orbit and ending after a reset. A single response is this change from baseline; a connected pair response is the two-deletion change minus the two single changes. A gap greater than 315 admission steps includes two complete clean phase periods, so by reset no pair correction survives past that gap. With the first deletion anchored in one period, summing responses gives (−24,10) at order one and (78,−78) at order two. There are 181 pairs with a nonzero response, and the latest nonzero separation is only 51 admission steps (102 in odd-sum units); the latter is a two-deletion observation, not an all-orders reset bound.

For the Taylor remainder, start a copy on the clean orbit seven aligned periods before the stationary observation period and use identical independent admissions thereafter. If there are at most two deletions in those seven periods, they include two consecutive deletion-free periods, which couple the states exactly. The stationary expected period reward therefore differs from the finite-window expected reward by O(ε³). In that finite window, the ordinary Boolean difference expansion gives the constant, single and pair terms. Every nonzero single or pair contribution to the observed period comes from within the retained window: farther deletions either are separated by a reset, or have finished their entire response before the observation period. Translating by whole periods and summing the finite responses across their affected reward periods gives the per-105 coefficients above. The same reset makes the deterministic p=1 endpoint and the limit from below agree.

## Exact replay

The first function is the query-certificate enumeration with its queue retained. The rest augments it with input bits, retirements and the two-deletion calculation.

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
  const seed=[N%P,occ,(a[N-1]-(N-1)+8)/2,pr,co];
  const queue=[seed],seen=new Set([seed.join(",")]); let maxHoles=0,arg=null;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  for(let p=0;p<queue.length;p++){
    let [n,occ,u,pr,co]=queue[p], mustStop=false;
    for(let j=0;j<9;j++){
      if(occ&(1<<(2*j))) continue;
      const bit=1<<(u+j);
      if(pr&bit) continue;
      const forced=(co&bit)||gcd(2*n-17+2*(u+j),P)>1;
      const filled=occ|(1<<(2*j));
      const holes=Array.from({length:9},(_,i)=>i).filter(i=>!(filled>>i&1)).length;if(holes>maxHoles){maxHoles=holes;arg=[queue[p],j];}if(!(filled&1))return {failure:"old hole", state:queue[p], j};
      if(Math.abs(1+2*(j-u))>11)return {failure:"large jump", state:queue[p], j};
      const next=[(n+1)%P,filled>>1,j,pr>>1,(co|bit)>>1], key=next.join(",");
      if(!seen.has(key)){seen.add(key);queue.push(next);}
      if(forced){mustStop=true;break;}
      pr|=bit;
    }
    if(!mustStop)return {failure:"escaped window",state:queue[p]};
  }
  let reset=0, argReset=null;
  for(const st of queue){
    let m=st[1], t=0;
    // Clean steps choose the least unused value of the required parity.
    while(m!==255){
      let j=0;while(m>>j&1)j+=2;
      m=(m|(1<<j))>>1;t++;
      if(t>16)throw Error("reset failed");
    }
    if(t>reset){reset=t;argReset=st;}
  }
  const seedHoles = Math.max(...a.slice(1).map((_,i)=>i+1-a.slice(1,i+2).filter(v=>v<=i+1).length));
  return {queue,states:queue.length, seed, sharp:[a[5]-5,a[11]-a[10]],maxHoles,arg,reset,argReset,seedHoles};
}
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x), eligible=s=>gcd(s,105)===1;
function init([n,m,j,P,C]){let B=P;for(let bit=0;bit<17;bit++)if(eligible(2*n-17+2*bit)&&!(C>>bit&1))B|=1<<bit;
return [n,m,j,B,P|C];}
function step(st,omit=false){let [n,m,j,B,T]=st;
for(let k=0;k<=8;k++)if(!(m>>(2*k)&1)){
const b=1<<(j+k); T|=b;
if(!(B&b)){ const h=(T&1)?0:(B&1),u=1-(T&1),Nm=(m|(1<<(2*k)))>>1;if(!((m|(1<<(2*k)))&1))throw Error("hole");
return [[(n+1)%105,Nm,k,(B>>1)|((eligible(2*n+17)&&!omit)?(1<<16):0),T>>1],h,u];}}
throw Error("window");
}
const equal=(x,y)=>String(x)===String(y);
function run(x,len,om=-1){let H=0,U=0;for(let i=0;i<len;i++){const [y,h,u]=step(x,i===om);x=y;H+=h;U+=u;}return [x,H,U];}
const states=certify().queue;
const phase=states.filter(x=>x[0]===13).map(init);
const root=run(phase[0],105)[0];
if(states.length!==4826||phase.length!==55||String(root)!=="13,927,5,85174,509"||
   phase.some(x=>!equal(run(x,105)[0],root))) throw Error("synchronizer");
const period=run(root,105);
if(!equal(period[0],root)||period[1]!==12||period[2]!==18) throw Error("period");
const T=105,L=7*T, base=run(root,L), ok=i=>eligible(2*(13+i)+17);
const singles=new Map(), C1=[0,0], C2=[0,0];
for(let i=0;i<4*T;i++)if(ok(i)){
 const a=run(root,L,i); if(!equal(a[0],root))throw Error("single tail");
 singles.set(i,a);
 if(i<T){C1[0]+=a[1]-base[1];C1[1]+=a[2]-base[2];}
}
function run2(a,b){let x=root,H=0,U=0;
 for(let i=0;i<L;i++){const [y,h,u]=step(x,i===a||i===b);x=y;H+=h;U+=u;}
 return [x,H,U];
}
let nonzero=0,maxGap=0;
for(let i=0;i<T;i++)if(ok(i))for(let j=i+1;j<=i+3*T;j++)if(ok(j)){
 const a=singles.get(i),b=singles.get(j),c=run2(i,j);
 if(!equal(c[0],root))throw Error("pair tail");
 const h=c[1]-a[1]-b[1]+base[1],u=c[2]-a[2]-b[2]+base[2];
 C2[0]+=h;C2[1]+=u;
 if(h||u){nonzero++;maxGap=Math.max(maxGap,j-i);}
}
if(String([C1,C2,nonzero,maxGap])!=="-24,10,78,-78,181,51")throw Error("response");
console.log({period:period.slice(1),C1,C2,nonzero,maxGap});
```
