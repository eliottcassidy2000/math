# Six-site joint patches recover row 110 from 93,413 two-value bands

For the first **262,144** odd-prime half-gaps, through **3,681,151**, one may replace **93,413 exact measurements** by their ordinary four-wide bands and parities (the values 1 and 2 are still exact). Every one of the resulting independent choices preserves the *entire* row 110 and the earlier leading wall. The common continuation is binary by row 112. No measured pair sums or reads of the omitted values are used by the verifier.

This adds explicit multi-input patches to the [single-patch exact seed](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md), and uses the same general grouping cue as [Euclid's eight-gap experiment](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md). [Shannon's grouped bank](https://github.com/eliottcassidy2000/math/blob/cdb5b2bc1ada2511cbdb4443f388f564d740787a/research/shannon-gilbreath-row110-four-site-grouped-coarse-bank-83282.md) uses four-site groups and a lane/cap target; [Gauss's joint interval box](https://github.com/eliottcassidy2000/math/blob/1f5fcc683fb19ab95ca795bd0959df127bc0bdd2/research/gauss-gilbreath-row110-155484-coarse-box-certificate.md) already achieves a larger exact erasure bank by a different method. This is **not** an overall erasure record. Its feature is a small exact menu per contact group, without any interval relaxation inside that group.

## Group unions, not whole backward cones

For a group of s≤6 sites, assign every subset of the s alternate heights on the reference tape. At each row take the leftmost and rightmost cells touched by *any* of the 2^s−1 alternate assignments, ignoring assignments already equal to the reference. This per-row union interval, not a 110-row light cone, is the reservation for that group. Intervals from different groups must have a vacant cell between them whenever both are live, so no child reads perturbed parents from two groups. Induction gives exact composition for all simultaneous choices. Each group is independently required to die by row 110.

Our left-to-right greedy search tries up to s eligible sites lying within 2s top positions of the first, and shortens the proposed group if it fails. It tracks the rightmost active reserved address at each depth. Counts from the same search with maximum sizes 2,3,4,5,6 are **53,559; 66,703; 77,066; 85,896; 93,413**. For the six-site certificate the numbers of accepted groups of sizes 1 through 6 are (5,947,1,439,635,342,219,13,370). The verifier needs only 868,938 nontrivial group variants, on a canonical tape taking the lower entry of every selected band. The mask is designed offline on a complete reference; the verifier is not given the omitted exact heights and recovers the seed using only the given measurements.

The sites are all beyond the support of the pre-seed leading edge. The exact shared seed and continuation are verified against the witness; no indefinite renewal assertion follows.

```js
function groups(N,d,K,record=null){
 let ps=[],raw;
 if(record)raw=record.low;
 else {
 const sie=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));
 for(let p=2;p<sie.length&&ps.length<N+2;p++)if(!sie[p]){ps.push(p);for(let k=p*p;k<sie.length;k+=p)sie[k]=1;}
raw=Uint8Array.from({length:N},(_,i)=>{const g=(ps[i+2]-ps[i+1])/2;if(g>253)throw Error('input cap');return g;});}
 const R=[raw];
 for(let t=1;t<=d;t++){const old=R[t-1],row=Uint8Array.from({length:old.length-1},(_,i)=>Math.abs(old[i+1]-old[i]));R.push(row);}

 const front=new Int32Array(d).fill(-2),L=new Int32Array(d),H=new Int32Array(d);
 const V=new Uint8Array(d+2*K+4),W=new Uint8Array(d+2*K+4),chosen=[],hist=Array(K+1).fill(0);
 let tested=0;
 if(R.some(v=>v[0]>1))throw Error('wall head');
 const alternate=g=>{const u=3+4*Math.floor((g-3)/4)+((g-3)&1);return u===g?u+2:u;};
 function groupOk(ids){
  L.fill(N+1);H.fill(-1);
  for(let s=1;s<(1<<ids.length);s++){
   tested++;
   let first=ids.length,last=-1;for(let i=0;i<ids.length;i++)if((s>>i)&1){first=Math.min(first,i);last=i;}
   let from=ids[first],to=ids[last];
   if(from<=front[0]+1)return false;
   V.set(R[0].subarray(from,to+1),0);
   for(let i=first;i<=last;i++)if((s>>i)&1)V[ids[i]-from]=alternate(R[0][ids[i]]);
   H[0]=Math.max(H[0],to);let gone=false;
   for(let t=0;t<d;t++){
    const l=from-1,r=Math.min(to,N-t-2),a=R[t],b=R[t+1];let f=r+1,h=l-1;
    for(let x=l;x<=r;x++){const y=x===from-1?a[x]:V[x-from],z=x===to?a[x+1]:V[x+1-from],w=Math.abs(y-z);W[x-l]=w;if(w!==b[x]){if(f===r+1)f=x;h=x;}}
    if(h<f){gone=true;break;}
    if(t+1<d&&f<=front[t+1]+1)return false;
    V.set(W.subarray(f-l,h-l+1),0);from=f;to=h;if(t+1<d)H[t+1]=Math.max(H[t+1],h);
   }
   if(!gone)return false;
  }
  return true;
 }
 if(record){for(const ids of record.groups){
  if(ids[0]<=d||!groupOk(ids))throw Error('group verification');
  chosen.push(ids);hist[ids.length]++;for(let t=0;t<d;t++)if(H[t]>=0)front[t]=H[t];
 }}else for(let i=d+1;i<N;i++){
  if(R[0][i]<=2||i<=front[0]+1)continue;
  let possible=[i];for(let j=i+1;j<N&&j<=i+2*K&&possible.length<K;j++)if(R[0][j]>2)possible.push(j);
  while(possible.length&&!groupOk(possible))possible.pop();
  if(!possible.length)continue;chosen.push(possible);hist[possible.length]++;
  for(let t=0;t<d;t++)if(H[t]>=0)front[t]=H[t];
  i=possible.at(-1);
 }
 return {N,d,K,raw:R[0],seed:R[d],chosen,num:chosen.reduce((x,y)=>x+y.length,0),hist,tested,prime:ps.at(-1)};
}
function verification(K){
 const A=groups(262144,110,K),low=A.raw.slice();
 for(const sites of A.chosen)for(const j of sites){const g=low[j];low[j]=3+4*Math.floor((g-3)/4)+((g-3)&1);}
 const V=groups(262144,110,K,{low,groups:A.chosen});
 if(String(A.seed)!==String(V.seed)||A.num!==V.num)throw Error('canonical replay');
 let w=V.seed,t=110;
 while(w.some(x=>x>1)){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));t++;if(w[0]>1)throw Error('wall');}
 if(t!==112)throw Error('reset');
 return {n:A.num,checks:A.tested,verify:V.tested,groupHistogram:A.hist,prime:A.prime};
}
const r=verification(6);
if(r.n!==93413||r.verify!==868938||r.prime!==3681151)throw Error(JSON.stringify(r));
```
