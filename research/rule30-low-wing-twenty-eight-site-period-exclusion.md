# Rule 30 left-wing doublings with old period at least four are 28 sites apart

The [eight-site exclusion](https://github.com/eliottcassidy2000/math/blob/9e503f3c767d7c9039284e82657582563145b33d/research/rule30-low-wing-eight-site-period-doubling-exclusion.md) can be extended with an exact finite graph of two complementary time phases. If a prefix first doubles from P to 2P at site j, and P≥4, **the next doubling is at least 28 sites farther in**. When P=2 the next cannot occur until j+21; the actual singleton doublings at 8 and 29 meet that smaller bound exactly. This improves the left strip in the [period-aligned macroscopic comparison](https://github.com/eliottcassidy2000/math/blob/1f6bc413f339487f4b90a80ebf80902ff6528837/research/rule30-period-aligned-macroscopic-cut-window-asymmetric-wings.md) to 28 floor(βk)−197, with its right strip, center time window, and all other hypotheses unchanged for large k. It still does not establish that the surviving interior parity is nonzero.

## Why the graph is exhaustive

In left-wing coordinates x_i(t)=u_t(−t+i), the update is x_i'=x_(i−2) XOR (x_(i−1) OR x_i). At a doubling write a=x_j, so a(t+P)=1 XOR a(t), and x_(j+1) has settled to 1. If the *first* following doubling is at j+d+1, its preceding bit x_(j+d) must be eventually zero, and the entire prefix up through j+d still has period 2P. Force that bit to zero. Its update demands x_(j+d−2)=x_(j+d−1) at every late time. Encode sites j+2 through j+d−1, using only one bit for the last pair, hence 2^(d−3) raw states. Each state has two possible next states labeled by a=0 or 1, clipped to the same last-pair constraint. This permits arbitrary drives a: no hypothesis about the earlier Rule 30 bits is introduced.

Delete single-phase graph vertices with zero surviving in- or outdegree, repeatedly; every state on a late periodic strip necessarily survives. Form the ordered product of the surviving graph with itself, requiring complementary labels for the two coordinates. A real orbit gives a product vertex (state at t, state at t+P). After P steps it must reach its coordinate swap, because the entire strip has period 2P. Thus a necessary condition is a positive power-of-two path length from a product state to its swap. The lookup tests every power of two, not only a cutoff: the exact forward reachable sets themselves form an eventually periodic sequence, and after entering that sequence, powers of two are checked modulo its repeat length by a second finite orbit.

For d=4,…,26 the only such paths with P even occur at d=20, and all four starting product states there allow solely P=2. For d≤3 the analytic eight-site proof already excludes a positive even P. Consequently when the old period is at least four the next doubling is not at j+1 through j+27. When the old period is two it cannot occur before j+21. This product test uses the *first* next doubling: one cannot replace the old 2P schedule by the newer schedule from a yet later part of the wing.

## Consequence for the dyadic cut

The first three doublings are at 3,8,29 (the first few sites are an exact short prefix, also checked in the eight-site note). Thereafter every further doubling is separated by at least 28. So through a left coordinate J≥29 the period divides 2^e with e=3+floor((J−29)/28). For the preperiod add the upper bounds on the time needed to see one full earlier period at each site, as in the macroscopic-cut proof. The first three bands have widths at most 3,5,21 with respective period bounds 1,2,4, and subsequent bands each have width 28. This gives preperiod less than 56·2^e. For b=floor(βk), choosing strip radius W=28b−197 gives J=W+1=28b−196 and e≤b−6. Then 56·2^e<2^b, so every start C≥2^b is safely in the eventual phase. The radius remains O(k), so the original shifted-cut light-cone conditions continue to hold at the center for large k. The right wing bound does not change.

## Exact replay

```js

function single(d){
 const n=2**(d-3), mask=n-1, st=new Int32Array(2*n).fill(-1);
 const head=new Int32Array(n).fill(-1), next=new Int32Array(2*n);
 const ind=new Uint8Array(n),out=new Uint8Array(n);
 for(let x=0;x<n;x++){
  const full=x|(((x>>(d-4))&1)<<(d-3));
  for(let a=0;a<2;a++){
   const z=full*4+2+a,u=((z<<2)^(z|(z<<1)))>>2;
   if(((u>>(d-3))^(u>>(d-4)))&1)continue;
   const p=u&mask,edge=2*x+a;
   next[edge]=head[p];head[p]=edge;ind[p]++;out[x]++;st[edge]=p;
  }
 }
 const dead=new Uint8Array(n),queue=new Int32Array(n);let h=0,t=0;
 const drop=x=>{if(!dead[x]){dead[x]=1;queue[t++]=x;}};
 for(let x=0;x<n;x++)if(!ind[x]||!out[x])drop(x);
 while(h<t){
  const x=queue[h++];
  for(let a=0;a<2;a++){const y=st[2*x+a];if(y>=0&&!dead[y]&&!--ind[y])drop(y);}
  for(let a=head[x];a>=0;a=next[a]){const y=a>>1;if(!dead[y]&&!--out[y])drop(y);}
 }
 const live=[];for(let x=0;x<n;x++)if(!dead[x])live.push(x);
 head.fill(-1);live.forEach((x,i)=>head[x]=i);
 return live.map(x=>[0,1].map(a=>st[2*x+a]<0?-1:head[st[2*x+a]]));
}

function powers(A){
 const n=A.length,m=n*n,out=Array.from({length:m},()=>[]);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)for(let a=0;a<2;a++)
  if(A[x][a]>=0&&A[y][1-a]>=0)out[x*n+y].push(A[x][a]*n+A[y][1-a]);
 let pass=[],maxOrbit=0;
 for(let p=0;p<m;p++){
  if(!out[p].length)continue;
  const target=(p%n)*n+Math.floor(p/n),history=new Map(), S=[];
  let cur=[p],key=cur.join();
  while(!history.has(key)){
   history.set(key,S.length);S.push(cur.includes(target));cur=[...new Set(cur.flatMap(q=>out[q]))].sort((a,b)=>a-b);key=cur.join();
  }
  const start=history.get(key),len=S.length-start;maxOrbit=Math.max(maxOrbit,S.length);
  let k=2;
  while(k<start){if(S[k]){pass.push([p,k]);break;}k*=2;}
  if(k<start)continue;
  let z=k%len, seen=new Set();
  while(!seen.has(z)){
   seen.add(z);if(S[start+(z-start%len+len)%len]){pass.push([p,start,len,z,S.map((b,i)=>b?i:-1).filter(i=>i>=0)]);break;}
   z=2*z%len;
  }
 }
 return {n,pass,maxOrbit};
}

const want=[2,0,4,4,2,0,11,3,8,8,20,19,12,0,5,3,26,0,22,8,37,4,14];
for(let d=4;d<=26;d++){
 const {n,pass}=powers(single(d));
 if(n!==want[d-4])throw Error("single "+d);
 if(d===20){
  if(pass.length!==4 || pass.some(x=>x[1]!==0||x[2]!==4||x[3]!==2||String(x[4])!=="2"))
    throw Error("period-two exception");
 }else if(pass.length)throw Error("paired "+d);
}

```

Three archive lenses: [unequal tournament seams](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/05-knowledge/results/tournament_unequal_triangle_seam_first_visible_motif_seven_20261211.md) retain differently sized wings; [two-ended Collatz barriers](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/research/collatz-two-ended-moving-barrier-removes-loglog.md) keep both moving marks; [unequal Witt precision](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/research/witt-projective-unequal-precision-pairwise-gluing.md) separates comparing a common phase from demanding equal registers. Here the extra coordinate is the named complementary half-period, and the conclusion concerns the actual Rule 30 singleton wing, not a different automaton.
