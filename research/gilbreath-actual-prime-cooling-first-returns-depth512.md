# Actual-prime first cooling returns across 512 prefix lengths

The [four-horizon census](https://github.com/eliottcassidy2000/abstract-structures/blob/ec31cab42a5fb779fbd83e8d4fd7574cc4a53964/abstract-concepts/gilbreath-depth118-actual-prime-cooling-rebound-census.md) finds immediate recovery after all 110 cool-to-hot transitions at prefix length 124, and [the same length through 100 million](https://github.com/eliottcassidy2000/math/blob/3aad221fb8ebd5055566ba517f848862ab9e5aa2/research/gilbreath-depth122-recovery-two-branches-100m-census.md) agrees. That fast recovery does **not** extend to every later prefix length, even below 30 million.

Scan all available starts among the 1,857,858 odd primes through 30,000,000, at half-gap prefix lengths 1 through 512. A height is cool if it is 0 or 1. A hot episode here specifically starts at a cool-to-hot transition; the first return is the first later cool height at that same start. We exclude episodes already hot at length one, and separately censor an episode truncated by the depth or prime cutoff.

* Exactly **1,148** episodes start at length 124 or later, and every one returns within the scan. The largest duration is **22** appends. The named witness starts at **17,049,367**, turns hot at length 129 (end prime 17,051,887), and first returns at length 151 (end prime 17,052,221).
* The heights of that witness, at lengths 128 through 151, are
```
0 12 11 11 11 9 9 9 8 8 8 8 8 8 8 8 8 4 3 2 2 2 2 1
```
* Across all onset lengths the largest *completed* duration is **110**, starting at length four on the block beginning at **11,113,789** and returning at length 114, ending at **11,115,761**. The maximum height on that episode is 45. Exactly four episodes are censored anywhere, with observed lengths 1,2,2,3, so none can obscure a longer fully observed episode. This says nothing about their true duration beyond the cutoff.

## Replay and scope

At length L, H[i] is the first entry at depth L−1 of the half-gap array starting at the ith odd prime. Thus H at the next length is just `abs(H[i+1]−H[i])`, and an increasing scan over i preserves the right input until it is used. Preserve the onset and peak by i rather than re-indexing each cohort by the final prime. This visits exactly 949,234,111 finite array cells past length one. A second direct triangular calculation from the individual prime intervals verifies both witnesses, independently of the across-start update. This is about integer cooling on genuine later windows, not just parity, but it supplies no infinite or leading-prime bound.

```js
function scan(limit=30000000,D=512){
const C=new Uint8Array(limit+1),P=[];for(let p=3;p*p<=limit;p+=2)if(!C[p])for(let i=p*p;i<=limit;i+=2*p)C[i]=1;for(let p=3;p<=limit;p+=2)if(!C[p])P.push(p);
const N=P.length-1,H=new Uint16Array(N),start=new Uint16Array(N),before=new Uint16Array(N),peaks=new Uint16Array(N),hist=Array(D+1).fill(0),hotCuts=Array(D+1).fill(0),recuts=Array(D+1).fill(0),big=[];let probes=0,max=0,witness=null,nStrong=0,maxDeep=0,deep=null,cross=0,xMax=0,xWitness=null;
for(let i=0;i<N;i++)H[i]=(P[i+1]-P[i])/2;
for(let L=2;L<=D;L++){const end=N-L+1;for(let i=0;i<end;i++){
 const u=H[i],v=Math.abs(H[i+1]-u);H[i]=v;probes++;
 if(u<=1&&v>1){start[i]=L;before[i]=u;peaks[i]=v;hotCuts[L]++;if(L>=124){cross++;if(v>xMax){xMax=v;xWitness={i,start:P[i],end:P[i+L],L,u,v};}}}
 if(!start[i])continue;
 if(v>1){if(v>peaks[i])peaks[i]=v;continue;}
 const a=start[i],w=L-a;hist[w]++;recuts[a]++;
 if(w>max){max=w;witness={i,p:P[i],end:P[i+L],a,L,w,peak:peaks[i],b:before[i]};}
 if(a>=124 && w>maxDeep){maxDeep=w;deep={i,p:P[i],end:P[i+L],a,L,w,peak:peaks[i],b:before[i]};}
 if(a===124){nStrong++;if(w!==1)throw Error("124 failure");}
 start[i]=0;
}}
const rem={};let deepest=null;for(let i=0;i<N;i++)if(start[i]){const a=start[i],L=Math.min(D,N-i);rem[L-a+1]=(rem[L-a+1]||0)+1;if(a>=124&&(!deepest||L-a+1>deepest.w))deepest={i,p:P[i],end:P[i+L],a,L,w:L-a+1};}
return {N,probes,hist:hist.slice(1,hist.findLastIndex(x=>x>0)+1),max,witness,maxDeep,deep,rem,deepest,nStrong,cross,xMax,xWitness,h124:hotCuts[124],rec124:recuts[124],nTransitions:hotCuts.reduce((x,y)=>x+y,0)};
}
const x=scan();
if(x.probes!==949234111||x.h124!==110||x.rec124!==110||x.cross!==1148||
   x.maxDeep!==22||x.deep.a!==129||x.deep.L!==151||x.deep.p!==17049367||
   x.max!==110||x.witness.p!==11113789||x.deepest!==null)
  throw Error("census");
console.log(x);
```
