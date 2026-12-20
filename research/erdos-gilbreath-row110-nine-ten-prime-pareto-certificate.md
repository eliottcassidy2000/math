# Exact zero-query Gilbreath seed: nine primes, or ten with the smallest possible ceiling

On the 262,144-gap band-and-parity prefix beginning at 3, two zero-query panels force the entire integer row 110 and binary row 112. Neither panel needs any intermediate or final prime supplied.

| Number of tests | Largest prime | Panel |
|---:|---:|---|
| 9 | 1409 | 3, 5, 13, 43, 47, 67, 761, 1223, 1409 |
| 10 | 1223 | 3, 5, 13, 17, 43, 47, 67, 71, 761, 1223 |

**These are the two Pareto-optimal points conditional on including 3 and 5**, in panel cardinality and largest test prime. The lower bounds use [Heraclitus's exact single-excursion rejection lists](https://github.com/eliottcassidy2000/math/blob/027bb7ce9222fa40cc6119c7029e9d313a98d2aa/research/heraclitus-gilbreath-row110-optimal-wheel-two-primitive-excursions.md). Any panel for arbitrary completions must already reject each unsafe single excursion. Seven additional tests are necessary by seven disjoint lists. If the largest test prime is below 1409, eight disjoint truncated lists are visible: from starts 141718 (ending 141719), 149677, 149678, 149680, 149683, 202315, 224658 and 224661. These respectively truncate to {19,67,1489} intersected with the cutoff (i.e. {19,67}), {17,101,1171}, {71}, {13}, {47,179,239}, {761,1237}, {1223}, {7,43}; the displayed versions take a cutoff of 1408 and smaller cutoffs only remove options. No panel below 1223 can work because the list {1223,2549} then has no test. The replay proves sufficiency for all compositions, not just one or two excursions. It independently confirms the nine-prime result reported by Shannon's reduced decision-diagram run.

## Trimming the part of the difference triangle that cannot meet new edits

Use the [18-prime full excursion certificate](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) to make a reference path from the coarse bands and the wheel alone. Enumerate all primitive deviations, whose endpoint displacement returns to zero. There are no unfinished deviations at the final layer for either panel. A group can close when the right frontier of every checked choice is too far to meet the next group's first possible change. But some groups now contain far too many compatible subsets to keep them all literally.

Instead, after processing all alternatives up to the next start s, retain the final occupied raw index (or merely the fact that it is strictly below s), plus the past altered cells at row t in columns z≥s−t−1. Histories agreeing on this record may merge. Any future edits start at or after s. Their leftward cone remains in z≥s−t, and every update touching this cone reads at most one left halo cell at z=s−t−1. Outside the cone the past results themselves remain unchanged. Thus future compositions of two merged histories produce identical outputs on the future cone; each representative already had the correct whole seed and safe wall outside it. The common rightmost occupancy restriction makes the legal next primitive choices identical. The scan counts merged histories but replays each distinct continuation only once. The separator remains safe after a merge: cells discarded at a cut cannot interact with any future edits, and the running frontier is never lowered.

The nine-test run has 43,703 primitive paths in 5,614 groups; it checks 265,212 representative extensions, with at most 900 states at one cut. The ten-test run has 37,399 primitive paths in 6,081 groups, 183,604 checked extensions and at most 512 states at one cut. Both verify the earlier wall and the entire integer seed without using the true reference tape except to generate the coarse input fixture. This settles the finite seed for these panels, not indefinite renewal.

```js

const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const low=Uint8Array.from({length:N},(_,i)=>{const x=(p[i+2]-p[i+1])/2;return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);});
function wheelPath(bands,Q){
 let cur=[3],layers=[],maxWidth=1;
 for(const l of bands){
  const next=new Map();
  for(const a of cur)for(const b of l<3?[l]:[l,l+2]){
   const z=a+2*b;
   if(Q.every(q=>z===q||z%q)&&!next.has(z))next.set(z,a);
  }
  if(!next.size)throw Error("no path");
  layers.push(Int32Array.from([...next].flat()));cur=[...next.keys()];maxWidth=Math.max(maxWidth,cur.length);
 }
 let z=cur[0];const r=new Int32Array(bands.length+2);r[0]=2;r[r.length-1]=z;
 for(let i=bands.length-1;i>=0;i--){
  const q=layers[i];let k=0;while(q[k]!==z)k+=2;
  z=q[k+1];r[i+1]=z;
 }
 return {r,maxWidth};
}

function certify(low,Q){
 const N=low.length,D=110,nom=wheelPath(low,Q),p=nom.r;
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
let ways=1n,groups=0,total=0,maxOpts=0,maxGroup=0,maxLife=0,which=null,stats={},fail=null,failType=null;
function replay(edits){
 let a=edits[0],b=edits.at(-1),right=b+2;
 const trace=[];
 const encode=(t,z,val)=>t*2**28+(z+t+1)*256+val;
 const v=new Int16Array(D+b-a+2),w=v.slice();
 v.set(R[0].subarray(a,b+1));for(const j of edits){v[j-a]+=d[j];trace.push(encode(0,j,v[j-a]));}
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){trace.push(encode(t,z,q));if(l>U)l=z;r=z;if(z===0&&q>1){failType=["wall",t,q];return null;}}
  }
  if(r<l){maxLife=Math.max(maxLife,t);return {right,trace};}
  right=Math.max(right,r+t+2);v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 failType=["seed",a,b,[...v.subarray(0,b-a+1)]];
 return null;
}

let maxStates=0, expansions=0;
function addr(x){return Math.floor((x%(2**28))/256);}
for(let k=0;k<pieces.length;){
 let opts=[{edits:[],trace:[],count:1n}],j=k,bar=pieces[k][0]+1;
 while(j<pieces.length&&pieces[j][0]<bar){
  const q=pieces[j++],old=opts.length;
  for(let r=0;r<old;r++){
   const u=opts[r];if(u.edits.length&&u.edits.at(-1)>=q[0])continue;
   const v=u.edits.concat(q),patch=replay(v);expansions++;
   if(patch===null){fail=v;break;}
   opts.push({edits:v,trace:patch.trace,count:u.count});bar=Math.max(bar,patch.right);
  }
  if(fail)break;
  const p=pieces[j]?.[0]??N;
  const map=new Map;
  for(const o of opts){
   const last=o.edits.at(-1)??-1;
   o.trace=o.trace.filter(x=>addr(x)>=p);
   const key=(last>=p?last:-1)+";"+o.trace.join(",");
   const prev=map.get(key);if(prev)prev.count+=o.count;else map.set(key,o);
  }
  opts=[...map.values()];maxStates=Math.max(maxStates,opts.length);
  if(opts.length>10000){failType=["oversize",k,j,bar];break;}
 }
 if(fail||failType)break;
 const width=j-k;stats[width]=(stats[width]??0)+1;
 const mass=opts.reduce((s,o)=>s+o.count,0n);
 maxGroup=Math.max(maxGroup,width);
 ways*=mass;groups++;k=j;
}
 if(fail||failType||active.length)throw Error(JSON.stringify({fail,failType,open:active.length}));
 if(R.some(a=>a[0]>1)||R[D].some((v,i)=>v>((i&1)?1:2)))throw Error("wall or seed");
 let C=R[D];for(let j=0;j<2;j++)C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));
 if(C.some(x=>x>1))throw Error("reset");
 return {N,closed,groups,maxGroup,maxLife,maxWidth:nom.maxWidth,last:p.at(-1),bits:ways.toString(2).length,maxStates,expansions,seed:R[D],path:p};
}

const cases=[
 [[3,5,13,43,47,67,761,1223,1409], "43703,5614,67,110,5,3681151,35163,900,265212"],
 [[3,5,13,17,43,47,67,71,761,1223], "37399,6081,51,110,5,3681151,31011,512,183604"],
];
for(const [q,expected] of cases){
 const v=certify(low,q);
 const got=[v.closed,v.groups,v.maxGroup,v.maxLife,v.maxWidth,v.last,v.bits,v.maxStates,v.expansions].join();
 if(got!==expected)throw Error(got);
 console.log(q.join(","),got);
}

```
