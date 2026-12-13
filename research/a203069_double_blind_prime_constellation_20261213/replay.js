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
  const queue=[seed],seen=new Map([[seed.join(','),0]]),pred=[[]],targets=new Set(); let maxHoles=0,arg=null;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  for(let p=0;p<queue.length;p++){
    let [n,occ,u,pr,co,run,age,hit]=queue[p], mustStop=false;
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
       if(!seen.has(key)){seen.set(key,queue.length);queue.push(next);pred.push([]);}pred[seen.get(key)].push([p,(pr&1)?1:0]);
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
  return {states:queue.length,best,argRun,seed,spans:[...spans].sort((a,b)=>a-b),residues:[...residues].sort((a,b)=>a-b),patterns:[...patterns].sort(),targets:[...targets],back};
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

const r=certify(), w=witnesses();
const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
if(r.states!==25542||r.best!==2||!same(r.spans,[6])||!same(r.patterns,['6,6'])||!same(r.residues,[47]))throw Error(JSON.stringify(r));
const forced=r.back.filter(row=>row[3]===1).map(row=>row[1]).sort((a,b)=>a-b);
if(!same(forced,[-30,-28,-24,-18,-16,-10,-6,-4,0]))throw Error('backward flags '+forced);
if(!same(w,{missedStamps:[51,53],missedPrimes:[53,59]}))throw Error(JSON.stringify(w));
const offsets=[...forced,6,12], blocked=new Set(offsets.map(x=>x+30)), used=new Set(),seen=new Set();
let last=-1, out=[];
for(let i=0;i<=60;i++)for(let j=i&1;;j+=2){
 if(used.has(j))continue;const s=last+j+1;seen.add(s);
 if(blocked.has(s))continue;
 used.add(j);last=j;out.push(j);break;
}
const blind=[...blocked].filter(x=>!seen.has(x)).map(x=>x-30);
if(!same(blind,[6,12])||out.at(-1)!==60||used.size!==61||[...used].some(x=>x>60))throw Error("isolated profile");
console.log({states:r.states,maxUnreadStampRun:r.best,pairGaps:r.patterns,residue:r.residues,forcedQueriedPrimeOffsets:forced,witness:w,isolatedBlindOffsets:blind});
