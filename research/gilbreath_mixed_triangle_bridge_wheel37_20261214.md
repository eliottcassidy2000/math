# Full subcritical mixed-triangle strip capacity through 37

The mixed strip still holds at most two named cones through physical cap 48. Capacity reaches **3 at cap 50**, **18 at cap 58**, and **179 at cap 64**, before indefinite repetition at 66. This refines the independently found [gap-66 maximum](https://github.com/eliottcassidy2000/math/commit/61b673de6157ccb3d4afe5e010edfa3478216474) and [cap-42 and cap-44 weighted edges](https://github.com/eliottcassidy2000/math/commit/689cdc513afeecfbf56888cb7298e87af1b0e395). The strip includes the ten marked depth-37 templates from the earlier [wheel-through-31 table](https://github.com/eliottcassidy2000/math/commit/879eab7ea4fafe8b9659aff66a80e7609e421c22); it has no hot quota outside those marked windows.

| Physical gap cap | Mixed strip | Five-hot alone | Two-hot alone |
|---:|---:|---:|---:|
| ≤40 | 1 | 1 | 1 |
| 42 | 2 | 1 | 1 |
| 44 | 2 | 2 | 1 |
| 46 | 2 | 2 | 1 |
| 48 | 2 | 2 | 2 |
| 50 | 3 | 2 | 2 |
| 52 | 3 | 2 | 2 |
| 54 | 4 | 2 | 4 |
| 56 | 7 | 5 | 4 |
| 58 | 18 | 7 | 12 |
| 60 | 59 | 30 | 29 |
| 62 | 87 | 42 | 48 |
| 64 | 179 | 91 | 88 |
| ≥66 | unbounded | unbounded | unbounded |

The first row is an upper bound of one even below a template’s own internal minimum cap. The finite-wheel values are exact, imposing necessary upper bounds on real consecutive-prime strips above 37. The achieving spacers are not known to be consecutive primes. The counts do not cover unnamed hot cones or the prime-3 apex.

## Three wheel updates, then interval scheduling

The maximum half-gaps at wheel primes 23, 29 and 31 are 20, 23 and 29, respectively. Each next prime (29,31,37) is greater than the preceding maximum, so it removes no two consecutive sites of its input wheel. In any four consecutive base units, at least two survive the 29 step and at least one of those survives 31. Hence for a center x surviving through 31 but vetoed by 37, its two nearest surviving neighbors before the last deletion can be found among four base units on either side of x. The span of those two neighbors is the new merged gap. This is a nine-unit local update, not a scan of the expanded wheel.

For each nine-unit neighborhood, the 29-lift determines which original neighbors are removed; there are only the marked residues plus one generic class. After that selection, the 31-lift determines whether either closest remaining neighbor—and thus which gap endpoint—moves. Use the one 37-lift which deletes x. CRT combines these choices without pretending that vetoes act on different copies of the window. If the marked center is already removed by 29 or 31, it cannot cause a last-stage merge. Add each true merge to the arc containing its center. All previous gaps still contribute a lower bound to the updated arc maximum, and every witness interval with surviving endpoints must contain a merged gap whose center it contains. Ends of the base period use the same nine neighbors across the wrap. New merges of size ≤20 cannot affect any subcritical answer: the weaker wheel through 31 already forbids two marks when the half-gap cap is below 20.

The 33,263 old-period lifts and 21 base arcs give a 698,523-entry arc table for the half-coordinate period 3,710,369,067,405. Restrict to the 2,416 legal typed placements through 37. Below the largest gap, cut each arc containing a gap beyond cap. No marked interval can cross such a cut: all of its internal gaps fit. Intervals in a single component can be joined when disjoint, by using all surviving units between the marks, and usable intervals in different components cannot be joined. Earlier overlap/abutment exclusion allows strict endpoint separation. Earliest-finish greedy scheduling therefore gives the exact count in each component (independently for each family or their union); the component spanning the period wrap is unrolled once. This avoids checking millions of ordered phase pairs. At the largest gap cap a single mark can repeat in every period.

Independently, a direct segmented sieve of all ten bridge spans up to six million half-units agrees with the small-cap result: six require 21, two need 22, and two need 23 in half-gap units. All six cap-42 witnesses have the same last-to-first distance 2,319,598 in half-units.

## Replay
```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const primes=[3,5,7,11,13,17,19,23], Q=primes.reduce((a,b)=>a*b,1), q=15015;
const steps=w=>[...w].reduce((a,g)=>a.concat(a.at(-1)+1+Number(g)),[0]);
const M=W.flatMap((w,id)=>{
 const z=steps(w);let r=[0],m=1;
 for(const p of primes){
  const veto=new Set(z.map(a=>(p-a%p)%p));
  r=r.flatMap(j=>Array.from({length:p},(_,k)=>j+k*m).filter(x=>!veto.has(x%p)));m*=p;
 }
 return r.map(x=>({id,x,end:x+z.at(-1),cap:Math.max(...[...w].map(g=>1+Number(g)))}));
}).sort((a,b)=>a.x-b.x);

const mod=(x,p)=>(x%p+p)%p;
const p=29, inv=Array.from({length:p},(_,i)=>i).find(i=>mod(i*Q,p)===1);
const cuts=[...new Set([1,Q+1,...M.flatMap(m=>[m.x,m.end])])].sort((a,b)=>a-b);
const seg=cuts.slice(1).map((y,i)=>({x:cuts[i],y,base:0,at:new Uint8Array(p)}));
const ok5=Array.from({length:q},(_,i)=>i).filter(x=>[3,5,7,11,13].every(p=>x%p));
let last=1,before=-1,bi=0,mi=0,n=0;
function put(x){
 if(x<=1)return;
 while(x>seg[bi].y)bi++;
 seg[bi].base=Math.max(seg[bi].base,x-last);
 if(before>=0){while(last>=seg[mi].y)mi++;const k=mod(-last*inv,p);seg[mi].at[k]=Math.max(seg[mi].at[k],x-before);}
 before=last;last=x;n++;
}

const p2=31, nLift=p*p2, TQ=Q*nLift, i2=Array.from({length:p2},(_,i)=>i).find(i=>mod(i*Q,p2)===1), L=seg.length;
const matrices=seg.map(()=>new Uint8Array(nLift)), bankCRT=Array.from({length:p2},(_,j)=>Array.from({length:p},(_,i)=>i+p*mod((j-i)*15,p2))); // 29^{-1} mod 31 = 15
let centerSeg=0;
function put31(a,b,x,y,z){
 while(centerSeg+1<L&&x>=seg[centerSeg].y)centerSeg++;
 const db=mod(-b*inv,p),dx=mod(-x*inv,p),dy=mod(-y*inv,p);
 const k2=mod(-x*i2,p2), row=bankCRT[k2], m=matrices[centerSeg];
 if(z-b>0){
  const g0=y-b;
  if(g0>=18)for(let j=0;j<p;j++)if(j!==db&&j!==dx&&j!==dy&&g0>m[row[j]])m[row[j]]=g0;
  const gl=(db===dy?z:y)-a;if(gl>m[row[db]])m[row[db]]=gl;
  if(db!==dy){const gr=z-b;if(gr>m[row[dy]])m[row[dy]]=gr;}
 }
}
const ok=x=>primes.every(r=>x%r);let prev=0;while(!ok(prev))prev--;let oldprev=prev-1;while(!ok(oldprev))oldprev--;
let ring=[oldprev,prev];const feed=x=>{ring.push(x);if(ring.length===5){put31(...ring);ring.shift();}};

const p3=37,n3=nLift*p3,f3=Array.from({length:p3},(_,i)=>i).find(i=>mod(i*Q,p3)===1),invLift=Array.from({length:p3},(_,i)=>i).find(i=>mod(i*nLift,p3)===1);
const c3=Array.from({length:p3},(_,k3)=>Array.from({length:p2},(_,k2)=>Uint16Array.from(bankCRT[k2],k12=>k12+nLift*mod((k3-k12)*invLift,p3))));
const newGap=seg.map(()=>new Uint8Array(n3));
let cseg=0;const px=new Uint8Array(9),py=new Uint8Array(9),stamp=new Uint32Array(p);
let epoch=0;
function prepCase(m,r,k29,ls,lf,rf,rs,which,x){
 const dx=py[4],dl=py[lf],dr=py[rf],d0=x[rf]-x[lf],dL=x[dl===dr?rs:rf]-x[ls],dR=x[rs]-x[lf];
 if(d0>20){for(let j=0;j<p2;j++)if(j!==dx&&j!==dl&&j!==dr){
  const row=r[j];if(which){if(d0>m[row[k29]])m[row[k29]]=d0;}else{for(let k=0;k<p;k++)if(stamp[k]!==epoch&&d0>m[row[k]])m[row[k]]=d0;}
 }}
 if(dL>20&&dl!==dx){const row=r[dl];if(which){if(dL>m[row[k29]])m[row[k29]]=dL;}else for(let k=0;k<p;k++)if(stamp[k]!==epoch&&dL>m[row[k]])m[row[k]]=dL;}
 if(dR>20&&dr!==dl&&dr!==dx){const row=r[dr];if(which){if(dR>m[row[k29]])m[row[k29]]=dR;}else for(let k=0;k<p;k++)if(stamp[k]!==epoch&&dR>m[row[k]])m[row[k]]=dR;}
}
function put37(x){
 const center=x[4];while(cseg+1<L&&center>=seg[cseg].y)cseg++;
 if(x[8]-x[0]<=20)return;
 const slot=mod(-center*f3,p3), map=c3[slot],m=newGap[cseg];epoch++;
 for(let i=0;i<9;i++){px[i]=mod(-x[i]*inv,p);py[i]=mod(-x[i]*i2,p2);}
 for(let i=0;i<9;i++){
  const k=px[i];if(stamp[k]===epoch)continue;stamp[k]=epoch;
  if(k===px[4])continue;let l=3,r=5;while(px[l]===k)l--;while(px[r]===k)r++;
  let ls=l-1,rs=r+1;while(px[ls]===k)ls--;while(px[rs]===k)rs++;
  prepCase(m,map,k,ls,l,r,rs,true,x);
 }
 prepCase(m,map,-1,2,3,5,6,false,x);
}
let rev=[];for(let x=0;rev.length<4;x--)if(ok(x))rev.push(x);
let ring37=rev.reverse();
function feed37(x){ring37.push(x);if(ring37.length===9){put37(ring37);ring37.shift();}}
for(let k=0;k<Q;k+=q)for(const a of ok5){const x=k+a;if(x%17&&x%19&&x%23){feed(x);feed37(x);put(x);}}
let u=2;while(!ok(u))u++;
feed(Q+1);feed(Q+u);put(Q+1);for(let x=1,j=0;j<4;x++)if(ok(x)){feed37(Q+x);j++;}
seg[0].at[mod(-inv,p)]=Math.max(seg[0].at[mod(-inv,p)],Q+u-before);

const maxBase=Math.max(...seg.flatMap(s=>[s.base,...s.at]));
const max31=Math.max(...seg.map((s,j)=>Math.max(...matrices[j].map((u,k)=>Math.max(u,s.base,s.at[k%p])))));
if(maxBase!==23||max31!==29||max31>=p3)throw [maxBase,max31];
const S=n3*L;
const width=new Uint8Array(S);let global=0;
for(let k=0;k<n3;k++)for(let j=0;j<L;j++){
 let b=seg[j],h=Math.max(b.base,b.at[k%p],matrices[j][k%nLift],newGap[j][k]);
 global=Math.max(global,h);width[k*L+j]=h;
}
const max37=global;
const offsets=W.map(steps);const MM=M.flatMap(m=>Array.from({length:n3},(_,k)=>({...m,k,xx:m.x+k*Q,ee:m.end+k*Q})).filter(z=>offsets[z.id].every(t=>(z.xx+t)%p&&(z.xx+t)%p2&&(z.xx+t)%p3)));
const cut=new Map(seg.map((a,i)=>[a.x,i]));
function idx(x){const k=Math.floor((x-1)/Q),j=cut.get(x-k*Q);if(j===undefined)throw x;return k*L+j;}
const bigQ=n3*Q;
const marks=MM.map(a=>({...a,i:idx(a.xx),j:idx(a.ee)}));
function capacities(h){
 if(h>=global)return ["cycle","cycle","cycle"];
 const bad=[];const comp=new Int32Array(width.length);let d=-1;
 for(let i=0;i<width.length;i++){comp[i]=d;if(width[i]>h){bad.push(i);d++;}}
 const buckets=Array.from({length:bad.length},()=>[]);
 for(const a of marks){let b=comp[a.i],c=comp[a.j];if(b!==c)throw [a,b,c];const off=b<0?bigQ:0;buckets[(b+buckets.length)%buckets.length].push([a.xx+off,a.ee+off,a.id]);}
 const out=[0,0,0];
 for(const k of buckets){
  const ends=[-1,-1,-1], ct=[0,0,0];k.sort((a,b)=>a[1]-b[1]);
  for(const [x,y,id] of k)for(const j of [0,id<6?1:2])if(x>ends[j]){ends[j]=y;ct[j]++;}
  for(let j=0;j<3;j++)out[j]=Math.max(out[j],ct[j]);
 }
 return out;
}
const ss=Array.from({length:global-18},(_,i)=>[i+19,...capacities(i+19)]);

if(n!==36495360||S!==698523||MM.length!==2416||max37!==33||bigQ!==3710369067405||JSON.stringify(ss)!=="[[19,1,1,1],[20,1,1,1],[21,2,1,1],[22,2,2,1],[23,2,2,1],[24,2,2,2],[25,3,2,2],[26,3,2,2],[27,4,2,4],[28,7,5,4],[29,18,7,12],[30,59,30,29],[31,87,42,48],[32,179,91,88],[33,\"cycle\",\"cycle\",\"cycle\"]]")throw Error(JSON.stringify(ss));
```
