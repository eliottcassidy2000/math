# The next-gap cap reduces to first zero hits on the even right edge

The [prefix diameter test](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md) propagates an interval of proposed *final gaps*. The [one-pass inverse](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md) finds the exact unit radius. There is a complementary forward characterization: **the first safe depth is the latest first zero hit among the interior even launches.** It locates the obstruction to local collapse and distinguishes it from the two final anchored trajectories. This does not prove an all-depth property of consecutive prime gaps.

## Exact criterion and witness

Let d_1,…,d_k be even drivers and let F_t(z) be the fold trajectory after t of them, starting at z. Fix an even cap B≥2. For any even center z in 2,4,…,B−2, the two flanking trajectories F_t(z−2), F_t(z+2) first merge **exactly** when the middle trajectory F_t(z) first hits zero.

Indeed nearest neighbors in the step-two input grid stay exactly distance two under an even fold: an even driver cannot lie strictly between adjacent even numbers. Until the flanking trajectories first merge they are therefore at distance four and have F_t(z) as their midpoint. On the first merge, the driver must be precisely that midpoint, sending it to zero. Conversely a first hit sends the flanks to the common value two. Once merged they stay merged, so no later folds reverse this certificate.

It follows that the image of all even launches in [0,B] is an adjacent pair at step k iff **every interior even launch has hit zero** by k. If the image is an adjacent pair, flanks agree. If all flanks agree, the images alternate between the two adjacent values of launches 0,2. Thus the least synchronizing step is the maximum of the first-hit times; an unhit center supplies an explicit two-flank witness against synchronization. Equivalently, the largest synchronizing even cap for a fixed driver prefix is the *smallest positive even launch that has not hit zero*. The boundary launch itself need not hit zero. This first unhit launch always exists because sufficiently large launches stay on the affine branch.

Now add the last odd driver W of the prime-2 wall. The synchronized adjacent pair has midpoint F_k(1), since an even fold commutes with taking the midpoint of adjacent even values. Hence the whole even cap gives height one iff both tests hold:

1. Every interior even launch hits zero on the even driver prefix.
2. The virtual launch 1 reaches F_k(1)=W just before the last odd fold.

Necessity includes the last fold: on the even grid the exact preimage of {1} under the W-fold is just {W−1,W+1}. This does not take W=1 as a hypothesis. Up to any early depth k the synchronization test uses only the k nearest old gaps, since the first k drivers are the right edge of their triangle. The final midpoint equality remains a separate nonlocal anchored test. This is the one-dimensional adjacency mechanism behind the [odd staircase sibling marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): local hits establish coalescence, not the correct final placement.

## Actual-prime benchmark and a nonprime obstruction

Replay all first 30,000 updates after the initial gap 1 (last prime 350411), using B equal to the larger of the actual new gap and the previous historical record. This covers the true gap, but requires its value at record steps and is **not** a uniform a priori bound.

* Every capped trial interval synchronized before the final odd fold. The latest first-hit time anywhere is **99** even drivers, at p=281797, cap 86, actual gap 6. The last unhit launch was **84**. Both virtual even launches 0 and 2 then gave final height one throughout the replay. Thus the entire even cap gave height one without requiring proposed endpoints to be prime.
* **28,131** of the 30,000 caps synchronized in at most 62 even folds. The other 1,869 synchronized in 63–99. There are **14** record updates with largest synchronization time 47 at the new record gap 72. This measures local synchronization separately from the final anchored test.
* Prior wall heights of one and a nonrecord cap alone are insufficient. For the positive tape (1,2,4,6,…,2m), m≥2, all earlier wall heights are one. Its latest right edge is (2m,2,0,…,0,1) by induction. Appending gap 2 gives height |2m−5|. For every odd m≥5 this is at least five and still one modulo four. These are even-gap tapes after the first gap, **not** consecutive-prime tapes. A proof must use prime arithmetic beyond unconditional stable previous wall height.

The immediate-next-prime condition remains essential: [Neményi's same-chart forward branch](https://github.com/eliottcassidy2000/math/blob/c7f0d4e1cff488761670321ccaf5a6c4b327a100/research/gilbreath_divergent_prime_tape_binomial_block_cost_and_flexible_congruence_locks_20261214.md) can pay for very large skipped gaps. The benchmark suggests a local arithmetic target: rule out a surviving even center below the next gap using only a short previous prime neighborhood, then prove the separate virtual-midpoint identity. No estimate accomplishing either uniformly is asserted.

## Replay

~~~js

function scan(N){
 const lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+3))+20,is=new Uint8Array(lim),p=[];
 for(let x=2;x<lim&&p.length<N+2;x++)if(!is[x]){p.push(x);for(let k=x*x;k<lim;k+=x)is[k]=1;}
 if(p.length!==N+2)throw Error("prime bound");
 const E=new Uint32Array(N+2);E[0]=1;
 let rec=0,full=0,badref=0,noearly=0,maxd=0,hard=null,record=[],fre=Array(10).fill(0),fails=[];
 for(let n=1;n<=N;n++){
  // E holds the old right edge, in forward folding order.
  const gap=p[n+1]-p[n], cap=Math.max(rec,gap);
  let lo=0,hi=cap,first=cap<=2?0:null,x=0,y=2;
  for(let t=0;t<n;t++){
   const d=E[t];x=Math.abs(x-d);y=Math.abs(y-d);
   if(lo<=d&&d<=hi){hi=Math.max(d-lo,hi-d);lo=0;}
   else if(lo>d){lo-=d;hi-=d;}
   else{const v=d-lo;lo=d-hi;hi=v;}
   if(first===null&&hi-lo<=2)first=t+1;
  }
  if(lo!==0&&lo!==1||hi<1||hi>2)fails.push([n,p[n],gap,cap,lo,hi]);
  if(x!==1||y!==1)badref++;
  if(first===null||first>=n)noearly++;
  if((first??n+1)>maxd){maxd=first??n+1;hard=[n,p[n],gap,cap,first,lo,hi];}
  fre[Math.min(9,first===null?9:Math.floor(Math.log2(first+1))) ]++;
  if(gap>rec){record.push([n,p[n],gap,first,lo,hi]);rec=gap;}
  let val=gap;
  for(let t=0;t<n;t++){const now=E[t];E[t]=val;val=Math.abs(val-now);}
  E[n]=val;if(val===1)full++;
 }
 return {N,end:p.at(-1),record,badref,noearly,maxd,hard,fre,fails:fails.slice(0,50),bad:fails.length,full};
}


function traceHard(N,cap){
 const s=new Uint8Array(450000),p=[];for(let i=2;p.length<N+2;i++)if(!s[i]){p.push(i);for(let j=i*i;j<s.length;j+=i)s[j]=1;}
 const E=new Uint32Array(256);E[0]=1;
 for(let n=1;n<N;n++){
  let h=p[n+1]-p[n];for(let j=0;j<Math.min(n,256);j++){const v=E[j];E[j]=h;h=Math.abs(h-v);}
  if(n<256)E[n]=h;
 }
 const H=[];
 for(let z=2;z<cap;z+=2){let q=z,t=0;while(q&&t<E.length)q=Math.abs(q-E[t++]);H.push([z,t]);}
 const m=Math.max(...H.map(x=>x[1]));
 return {N,cap,prime:p[N],m,late:H.filter(x=>x[1]===m),drivers:[...E.slice(m-7,m+3)]};
}

const r=scan(30000), hit=traceHard(24584,86);
if(r.end!==350411||r.record.length!==14||r.full!==30000||r.noearly||r.badref||r.bad||r.maxd!==99||r.hard[0]!==24584||r.fre.slice(0,6).reduce((s,x)=>s+x,0)!==28131||hit.m!==99||JSON.stringify(hit.late)!=='[[84,99]]')throw Error("fold benchmark");
for(let m=2;m<=20;m++){
 let E=[1];
 for(let j=1;j<=m;j++){const D=[2*j];for(const d of E)D.push(Math.abs(d-D.at(-1)));if(D.at(-1)!==1)throw Error("earlier wall");E=D;}
 if(E.reduce((z,d)=>Math.abs(z-d),2)!==Math.abs(2*m-5))throw Error("ramp");
}
~~~
