# What actually cooled: two cap-32 prime rows and controlled boundary tests

A local shortest-time reset does not tell us which left cells it cools. We freeze an actual consecutive-prime row at depth 5, with 64 sites to the left of a marked boundary, and run the same strip with several prescribed boundary traces. This is a causal comparison in the difference recursion, not an assertion that the modified trace comes from any prime tape. Coordinates always label the **starting prime of a gap**, not its ending prime.

## Census and a new span-66 witness

Independently repeat the [parallel 22-packet census](https://github.com/eliottcassidy2000/math/commit/340c604ee36081c6dec7f735fb4dc86c9f1263bf) over starting odd primes through 30,000,000. [Hardy's forced valuations](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a) give half-gap coordinates congruent to (16,8,4,2,1) modulo (32,16,8,4,2), respectively. Enumerate nonnegative increases of total at most 12 (raw span ≤86), require the exact five midpoint-driver heights, and apply the wheel for 3 and 5 (six sites, so larger primes cannot veto). The five surviving shapes and occurrences are:

| raw span | half-gaps | occurrences | latest first break of marked start column |
|---|---|---:|---:|
| 62 | 16,8,4,2,1 | 7 | 8 |
| 66 | 16,8,4,2,3 | 10 | 25 |
| 78 | 16,8,4,2,9 | 2 | >2048 |
| 78 | 16,8,4,6,5 | 2 | 11 |
| 86 | 16,8,4,6,9 | 1 | 14 |

This reproduces the marked distinction at 2,201,051: its starting gap first breaks at 14, height 14; the gap starting at 2,201,039 (ending at 2,201,051) first breaks at 15, height 13. It is not a discrepancy.

The span-66 start **5,126,291** is another useful transport window. The actual marked starting gap is binary at every depth 5–24, with ones exactly at rows **5, 6, 9, 12, 16**. Its immediate left neighbor remains binary until its first break at row 44. Of the 22 packets, only this one and the longer-lived span-78 packet at 11,649,731 attain a fully binary 64-column left strip during the unbroken binary interval of the marked starting-gap column. Their first such rows are **20 and 30**, respectively. For the latter, this recovers the same threshold as [the reported 80-column extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797201249499019) and distinguishes it from the 32-column cutoff at row 24 in [Hardy's comparison](https://github.com/eliottcassidy2000/math/blob/e0014afcb042d00aeeddb411351165200eefc070/research/hardy_gilbreath_fourth_span_prime_transport_comparison_20261213.md).

## Exact fastest controlled cooling and pulse necessity

In a fixed snapshot at depth 5, a site d places left of the boundary at row t is independent of every later boundary choice if d>t−5. Its full support at the snapshot avoids the boundary. In the all-zero-boundary control, at each row before 20 for the span-66 start, and before 30 for the longer-lived span-78 start, there is at least one still-hot site satisfying that inequality. The replay checks these witnesses at all earlier rows. Thus **no choice of post-snapshot boundary values, even nonbinary ones, could have cooled all 64 earlier** from either marked snapshot.

The two equalities have different explanations inside the causal domain:

- At 5,126,291, the zero control never cools all 64 by row 24. At row 20 it still has heights 4,4,2,2 at distances 3,6,8,9. A single imposed 1 at any of rows **5–10** suffices for all 64 to be binary at row 20, with every other boundary sample zero. Among the five actual one-positions, exactly **5, 6, 9** work individually. So at this snapshot the minimum binary pulse count for attaining the earliest deadline is one.
- At 11,649,731, the zero control already cools all 64 by row 30; it remains binary thereafter under that control. The actual driver affects a nearer site earlier (distance 4 at row 10 is 1 in the prime replay, versus 2 with zero driving). But this difference does **not** hasten the whole-strip deadline. At this snapshot the minimum pulse count for attaining it is zero.

Only the first t−5 sites could have responded at row t. Neither the occurrence of a cap-32 packet nor subsequent binary status of remote cells assigns those cells to that packet. The long actual driver does certify persistence while it stays binary; the zero-control comparison is about the earliest deadline, not about which boundary occurs in arithmetic.

## Replay

One odd sieve checks 1,857,858 starting primes and all literal continuations through depth 2048 for the 22 occurrences. A second check uses direct trial division on just the two local neighborhoods. It recomputes the actual strip with boundary held to each recorded sample, the zero control, every single pulse at a possible input time, and the witnesses outside the causal domain.

```js
const maxStart=30_000_000,limit=maxStart+200_000,tMax=2048,left=64;
const b=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<=limit;p+=2)if(!b[p>>1])for(let m=p*p;m<=limit;m+=2*p)b[m>>1]=1;
const primes=[];for(let i=3;i<=limit;i+=2)if(!b[i>>1])primes.push(i);
const base=[16,8,4,2,1], pack=[];
function wheel(a){let off=[0];for(const v of a)off.push(off.at(-1)+2*v);return [3,5].every(q=>new Set(off.map(v=>v%q)).size<q);}
function D(a){return a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
function rec(a,i,b){if(i===5){let v=a;for(let j=0;j<5;j++){if(v[0]!==base[j])return;v=D(v);}if(wheel(a))pack.push([2*a.reduce((u,v)=>u+v,0),a.join(",")]);return;}for(let x=0;x<=b;x+=2*base[i])rec([...a,base[i]+x],i+1,b-x);}
rec([],0,12);pack.sort((a,b)=>a[0]-b[0]||a[1].localeCompare(b[1]));
const shapes=new Map(pack.map(([s,a])=>[a,{span:s,a,n:0, recs:[]}]));
function profile(i){
 const l=Math.min(i,left),v=new Int32Array(l+tMax+2);
 if(i-l+v.length>=primes.length)throw Error("sieve leaves too few right inputs"); for(let j=0;j<v.length;j++)v[j]=(primes[i-l+j+1]-primes[i-l+j])/2;
 const trace=[], leftTrace=[], widths=[];
 for(let t=0;t<=tMax;t++){
  if(t>=5){trace.push(v[l]);leftTrace.push(v[l-1]);let w=0;while(w<l&&v[l-w-1]<=1)w++;widths.push(w);}
  for(let j=0;j+1<v.length-t;j++)v[j]=Math.abs(v[j+1]-v[j]);
 }
 let end=trace.findIndex(x=>x>1);if(end<0)end=trace.length;
 let endL=leftTrace.findIndex(x=>x>1);if(endL<0)endL=leftTrace.length;
 const live=trace.slice(0,end), best=widths.slice(0,end).reduce((m,v)=>Math.max(m,v),0), joint=widths.slice(0,end).findIndex(x=>x>=32);
 let first=null, stable=null;
 for(let t=0;t<end;t++)if(widths[t]>=32){if(first===null)first=t+5;}else first=null;
 stable=first;
 return {p:primes[i],end:end+5,endL:endL+5,h:trace[end]??null,hL:leftTrace[endL]??null,ones:live.reduce((s,x)=>s+x,0),best,t32:joint<0?null:joint+5,stable};
}
let checked=0;
for(let i=0;i+5<primes.length&&primes[i]<=maxStart;i++){
 checked++;
 if(primes[i+1]-primes[i]!==32||primes[i+2]-primes[i+1]!==16||primes[i+3]-primes[i+2]!==8)continue;
 const g=primes.slice(i+1,i+6).map((v,j)=>(v-primes[i+j])/2);
 const s=shapes.get(g.join(",")); if(!s)continue;
 s.n++;s.recs.push(profile(i));
}
const full=[...shapes.values()].map(s=>({...s,recs:s.recs.sort((a,b)=>b.end-a.end||a.p-b.p)}));
console.log({checked, shapes:full.map(s=>({...s,recs:s.recs.slice(0,5),tot32:s.recs.filter(x=>x.t32!==null).length,long:s.recs.filter(x=>x.end>100).length,full:s.recs.filter(x=>x.end===tMax+1).length}))});
```

```js
const prime=n=>{if(n<2||(!(n&1)&&n!==2))return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const nxt=(x,d)=>{do{x+=d;}while(!prime(x));return x;};
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function sample(P,R=64,T=30){let q=[P];while(q.length<=R)q.unshift(nxt(q[0],-2));while(q.length<R+T+3)q.push(nxt(q.at(-1),2));
 let a=q.slice(1).map((v,i)=>(v-q[i])/2), init, trace=[], all=[];
 for(let t=0;t<=T;t++){if(t===5)init=a.slice(0,R);if(t>=5){trace.push(a[R]);all.push(a.slice(0,R));}a=D(a);}
 const j=trace.findIndex(v=>v>1),end=j<0?trace.length:j;
 const z=trace.slice(0,end), ones=z.flatMap((v,i)=>v?[i]:[]);const x0=init;
 const drive=w=>{let x=x0,rows=[];for(const v of w){rows.push(x);x=D(x.concat([v]));}return rows};
 const rows=drive(z),none=drive(z.map(()=>0)), cold=x=>x.every(v=>v<=1);
 if(JSON.stringify(rows)!==JSON.stringify(all.slice(0,end)))throw Error(P);
 const t=rows.findIndex(cold), m=ones.filter(i=>t>=0&&cold(drive(z.map((_,j)=>+(j===i)))[t])).map(i=>i+5);
 const impossible=none.map((x,j)=>x.flatMap((v,k)=>R-k>j&&v>1?[[R-k,v]]:[]).at(-1)||null);
 const arbitrary=Array.from({length:t},(_,i)=>i).filter(i=>cold(drive(z.map((_,j)=>+(j===i)))[t])).map(i=>i+5);
 if(t<0 || impossible.slice(0,t).some(x=>x===null))throw Error("missing light-cone witness");
 return {P,arbitrary,z:z.join(""),first:t<0?null:t+5,zeroFirst:none.findIndex(cold)<0?null:none.findIndex(cold)+5,singletons:m,zeroAtFirst:t<0?null:none[t].map((v,i)=>[R-i,v]).filter(([i,v])=>v>1),cap:Math.max(...init)};
}
console.log(sample(5126291));console.log(sample(11649731));
```
