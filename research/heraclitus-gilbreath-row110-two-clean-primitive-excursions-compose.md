# Any two clean primitive wheel excursions preserve the row-110 seed

This extends [Erdős's exhaustive primitive-excursion census](https://github.com/eliottcassidy2000/math/blob/c5a3c8d35a9969fc98d2afc50a2204879dcb895f/research/erdos-gilbreath-row110-all-primitive-wheel-excursions-mod3-5.md) on the same 262,144 odd-prime half-gap prefix ending at 3,681,151, with 1 and 2 exact, the standard bands starting at 3 and the two endpoint primes. A raw edit changes one half-gap by ±2. Its accumulated displacement shifts each candidate prime by a multiple of 4. A primitive excursion returns to zero displacement only at its own last edited gap. Each candidate must pass mod 3 and mod 5 (allowing equality with the testing prime). Call an excursion **clean** if it preserves the earlier normalized left wall and the entire integer row 110 on its own.

**Finite composition result.** Every pair of disjoint clean primitive excursions, in chronological order, also preserves the earlier wall and the entire row 110. Here disjoint means that the first excursion has completed before the second takes its first edit. This includes pairs whose live perturbations do meet; it is not just a spacing construction. It does not cover a bad constituent or arbitrary triples.

* 58,537 admitted primitive excursions; 58,524 clean and 13 not clean.
* If at least one member has four or more edits, 13,063 candidates pass the first screen and 3,095 are then screened out. Exact replay of the remaining 9,968 (141 with both lengths at least four) finds no counterexample.
* If both members have exactly two edits, 157,201 candidates pass the first screen and 37,130 are then screened out. Exact replay of the remaining 120,071 likewise finds no counterexample.
* In total, **130,039 exact joint replays**. The largest replayed spans are 47 and 64 respectively, and both families finish by row 110. Pairs at larger separation were not forbidden; the proof screens them rather than enumerating them.

## Why no pair can be missed

The streaming wheel retains distinct histories at every nonzero offset, and closes an excursion exactly on the first return to zero. This enumerates every admitted primitive shift without a length bound. After closure the shifted marks of one excursion do not affect the arithmetic test in any later excursion.

For an earlier clean excursion, let R_t be the rightmost changed cell at living row t, and let j be the start of the later excursion. Its living positions cannot be left of j−t. Thus the two patches cannot share a child until a living row with j < R_t+t+2. A patch identical to the underlying row at any depth stays identical in isolation forever. If there is no such t before either isolated lifetime ends, no joint interaction ever occurs: induction up to the first potential joint child gives the two isolated replays, and when one has died only the other propagates. This generalizes the [one-sided live frontier](https://github.com/eliottcassidy2000/math/blob/f8651349f3fd4f0d5a247b80c67cb445d0f87ee7/research/heraclitus-gilbreath-row110-one-sided-live-frontier-eight-gap-bank.md) from a bank design to an all-distance screening rule. The replay handles the remaining interacting cases without linearizing absolute differences.

```js
function joinCensus(N,D,only22=false){
 const F=new Uint8Array(4000001),p=[];for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
 const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];for(let t=1;t<=D;t++){const a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}
 if(p.at(-1)!==3681151||R.some(x=>x[0]>1))throw Error("reference");
 const d=Int8Array.from(R[0],g=>g<3?0:((Math.floor((g-3)/2)&1)?-2:2));
 let active=[],runs=[];
 function pass(i,H){const v=p[i+2]+4*H;return (v===3||v%3!==0)&&(v===5||v%5!==0);}
 for(let i=0;i<N;i++){
  const s=d[i]/2,next=[];
  for(const a of active){
   const h=a.H+s;if(pass(i,a.H))next.push(a);
   if(s&&!h)runs.push([...a.e,i]);else if(s&&pass(i,h))next.push({H:h,e:[...a.e,i]});
  }
  if(s&&pass(i,s))next.push({H:s,e:[i]});active=next;
 }
 const B=new Int16Array(3*D+200),C=B.slice();
 function replay(e,f=null){
  let l=e[0],r=(f??e).at(-1),hor=r-l;
  if(hor+D+1>B.length)throw Error("temporary width");
  B.set(R[0].subarray(l,r+1));for(const i of e)B[i-l]+=d[i];if(f)for(const i of f)B[i-l]+=d[i];
  let a=B,b=C,wall=l===0&&a[0]>1,cap=false,exact=false,next=r+2,limits=[r+2],first=null;
  for(let t=1;t<=D;t++){
   const x=Math.max(0,l-1),y=Math.min(r,N-t-1),old=R[t-1],now=R[t];let u=Infinity,v=-1;
   for(let j=x;j<=y;j++){
    const s=j>=l&&j<=r?a[j-l]:old[j],w=j+1>=l&&j+1<=r?a[j+1-l]:old[j+1];
    const g=Math.abs(s-w);b[j-x]=g;if(g===now[j])continue;u=Math.min(u,j);v=j;
    if(j===0&&g>1)wall=true;
    if(t===D){exact=true;if(first===null)first=[j,now[j],g];if(g>(j%2?1:2))cap=true;}
   }
   if(v<0)return {life:t,next,wall,cap,exact,limits,first};
   limits.push(v+t+2);next=Math.max(next,v+t+2);
   b.copyWithin(0,u-x,v-x+1);l=u;r=v;[a,b]=[b,a];
  }
  return {life:D+1,next,wall,cap,exact,limits,first};
 }
 const singles=[],badSolo=[];
 for(const e of runs){const a=replay(e);if(a.wall||a.exact)badSolo.push({e,a});else singles.push({e,a});}
 singles.sort((a,b)=>a.e[0]-b.e[0]);const grid=Array.from({length:N},()=>[]);
 for(const x of singles)grid[x.e[0]].push(x);
 let offered=0,screened=0,cases=0,both=0,peak=0,maxSpan=0,fail=[];
 for(const u of singles){
  const {e,a}=u, end=e.at(-1);
  for(let j=end+1;j<a.next&&j<N;j++)for(const v of grid[j]){
   if((e.length===2&&v.e.length===2)!==only22)continue;
   offered++;
   let possible=false;for(let t=0;t<Math.min(a.life,v.a.life);t++)if(j<a.limits[t]){possible=true;break;}
   if(!possible){screened++;continue;}
   cases++;if(e.length>=4&&v.e.length>=4)both++;
   const z=replay(e,v.e);peak=Math.max(peak,z.life);maxSpan=Math.max(maxSpan,v.e.at(-1)-e[0]);
   if(z.wall||z.exact)fail.push({e,f:v.e,z});
  }
 }
 return {primitive:runs.length,singles:singles.length,badSolo:badSolo.length,offered,screened,cases,both,peak,maxSpan,fail};
}
const r=joinCensus(262144,110);
if(r.primitive!==58537||r.singles!==58524||r.badSolo!==13||r.offered!==13063||r.screened!==3095||
   r.cases!==9968||r.both!==141||r.peak!==110||r.maxSpan!==47||r.fail.length)throw Error(JSON.stringify(r));
const s=joinCensus(262144,110,true);
if(s.primitive!==58537||s.singles!==58524||s.offered!==157201||s.screened!==37130||s.cases!==120071||s.both||s.peak!==110||s.maxSpan!==64||s.fail.length)throw Error(JSON.stringify(s));
```

All conclusions are on the specified finite coarse-and-wheel input family. They neither certify renewable seeds nor assert these alternative integer tapes are actual prime tapes.
