# The exact width-22 Rule 30 optimizer is a 14-gap cycle

The [width-22 exclusion of 3411](https://github.com/eliottcassidy2000/math/blob/d647eb302b4ca75771c27cc0ef0b4188021fe6f5/research/rule30-width22-critical-gap-cycle-excluded-linear-deficit.md) gave a strict but nonsharp upper bound of 19/77 on the three-zero gap share. Building the complete 22-column subset graph closes the **strip** problem. Its sharp maximum gap share is **3/14**, and its sharp maximum elapsed share is **6/23**. Both are attained by the same unique critical cycle:

    34111341413411   (up to rotation).

There are three 3-gaps among fourteen gaps spanning 46 zero-phase sample intervals. Those three take 12 of the 46 intervals. The cycle is a rotation of one 3411 lap concatenated with the 11-edge off-critical portion of the [old width-21 cheap detour](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md), without its closing three critical edges. The cycle itself repeats only in a finite-width free-boundary model; this is not a periodicity statement for the impulse.

## Exact finite bounds

For a path of m complete gaps with K three-zero gaps and elapsed sample length L, the sharp uniformly valid bounds are

    14K − 3m ≤ 77,         46K − 3L ≤ 238.

If the block begins after at least one earlier complete gap, the constants improve exactly to 66 and 204. The startup seven 3-gaps, or the six 3-gaps after a gap 1, attain the respective bounds for both weights. The actual Rule 30 impulse, **if the center eventually alternates**, must satisfy these inequalities on the resulting gap path. We do not exclude alternation or assert that the actual impulse realizes the maximum.

## Verification

A vertex retains precisely the set of possible 22-bit rows directly after processing a marked zero-phase sample and its two updates, as in the [21-column convention](https://github.com/eliottcassidy2000/math/blob/94b1e121e31c64be30898672a1bf4557d8753cce/research/rule30-width21-sharp-gap-three-frequency-and-time-share.md). On each two-step transition the exterior input is freely chosen, but the retained output is computed by Rule 30. Hash buckets are only lookup keys; equality of subsets is tested exactly. The full reachable graph has **6547 vertices and 12195 edges**.

For each weight, relax integer longest-path potentials from each of the complete start sets named in the code. The verified inequalities give the upper bounds by telescoping. Every closed walk attaining a bound in the limit must use only tight edges; iteratively deleting vertices with no tight predecessor or no tight successor leaves precisely one 14-cycle for either weight. The replay verifies its word from a reachable vertex. Since every finite repetition is realizable, finite branching yields a single infinite free-boundary strip with the complete periodic label trace. This is why the asymptotic bounds for the strip are attained.

## Replay

```js


function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}


const E=fullGapGraph(22);
if(E.length!==6547||E.flat().filter(x=>x>=0).length!==12195)throw Error("census");
const N=E.length,all=E.map((_,i)=>i),reached=[...new Set(E.flat().filter(v=>v>=0))];
function potential(W,I){
 const D=new Int32Array(N).fill(-1000000);for(const i of I)D[i]=0;
 for(let j=0;j<N;j++){
  let b=false;
  for(let a=0;a<N;a++)if(D[a]>-1000000)for(let g=0;g<4;g++){
   const v=E[a][g];if(v>=0&&D[v]<D[a]+W[g]){D[v]=D[a]+W[g];b=true;}
  }
  if(!b){
   if(E.some((r,a)=>D[a]>-1000000&&r.some((v,g)=>v>=0&&D[v]<D[a]+W[g])))throw Error("potential");
   return D;
  }
 }
 throw Error("positive cycle");
}
function walk(a,w){for(const d of w){a=E[a][Number(d)-1];if(a<0)throw Error("bad edge");}return a;}
function core(W,D){
 const T=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&D[v]===D[a]+W[g]?[[v,g+1]]:[]));
 let V=new Set(all);
 for(;;){
  const incoming=new Set();
  for(const a of V)for(const [v] of T[a])if(V.has(v))incoming.add(v);
  const Z=new Set([...V].filter(a=>incoming.has(a)&&T[a].some(([v])=>V.has(v))));
  if(Z.size===V.size)break;V=Z;
 }
 if(V.size!==14||!V.has(2613))throw Error("core size");
 let a=2613,w="",S=new Set();
 do{
  S.add(a);const next=T[a].filter(([v])=>V.has(v));
  if(next.length!==1)throw Error("branch");
  const [v,g]=next[0];a=v;w+=g;
 }while(a!==2613&&!S.has(a));
 if(a!==2613||S.size!==14||w!=="34111341413411")throw Error(w);
 return w;
}
const A=[[-3,-3,11,-3],[-6,-9,34,-15]],expect=[[77,66],[238,204]];
for(let i=0;i<2;i++){
 const W=A[i],p=potential(W,[0]),q=potential(W,reached);
 if(Math.max(...p)!==expect[i][0]||Math.max(...q)!==expect[i][1])throw Error("max");
 const a=walk(0,"3333333"),b=walk(walk(0,"1"),"333333");
 if(a!==b||p[a]!==7*W[2]||q[b]!==6*W[2])throw Error("sharp transient");
 console.log(core(W,potential(W,all)));
}
if(walk(0,"341413411")!==2613)throw Error("reachability");
```
