# Exact suffix-mass envelope for the next gap

There is a simple exact maximum for a complete launch interval whose right end reaches the total driver mass. It gives a closed formula for the unit-height radius on the first 16,384 genuine prime prefixes, without testing individual trial gaps or imposing a chart on the trial.

## Last-reflection maximum

Let A_0,...,A_{m−1} be nonnegative drivers, let S be their sum, and write S_{>t}=Σ_{u>t} A_u and S_{<t}=Σ_{u<t} A_u. Put F(x)=|...||x−A_0|−A_1|...−A_{m−1}|. Then for U>=0,

    max_{0<=x<=S+U} F(x) = max(U, max_t (A_t−S_{>t})).

This also holds on the even lattice if all drivers and U are even. Proof: if no comparison reflects, F(x)=x−S<=U. If the last strictly negative comparison is t, the remaining entries thereafter only subtract, hence F(x)=A_t−z_t−S_{>t} <= A_t−S_{>t}. Conversely the all-subtract launch x=S+U attains U. For any t with A_t−S_{>t}>0, launch x=S_{<t}. It subtracts until entering t at 0; the reflection gives A_t, and the remaining drivers cannot reflect it because their total is smaller. This exactly attains A_t−S_{>t}. Empty drivers are allowed, with no second term.

Consequently, if every A_t<=U+S_{>t}, the exact largest initial cap forcing F<=U is S+U, because the affine ray fails just beyond it. If the inequality fails at t, the particular launch S_{<t} already witnesses failure. The number of such exceptional t, for U>0, is at most log2(1+S/U): scanning backward, adding an exceptional driver more than doubles the current U-plus-tail-mass. For an arbitrary launch the only ways to finish above U are to stay on the all-subtract ray or to reflect last at one of those exceptional t with incoming height <A_t−S_{>t}−U.

## The actual wall: an exact one-line cap, and a binary sufficient test

Freeze the true prefix and remove the final odd wall comparison from the right-edge drivers. If the previous wall was 1, the new wall is |F(x)−1|. For even launches x, height 1 is equivalent to F(x)<=2. Thus the sufficient inequalities become A_t<=2+S_{>t}. Stronger still, each later driver equal to 2 mod 4 pays at least 2 units of mass, regardless of its height. So the following two checks suffice:
1. A_t <= 2+2 #{u>t : A_u is 2 mod 4} for every interior driver.
2. The next genuine gap is at most 2+2 #{u : A_u is 2 mod 4}.

In the streaming replay, **both stronger binary-budget checks held at all 16,384 depths** (endpoint 180533), including all 14 records. In particular the largest initial even-launch cap at every checked depth is **exactly S+2**, not just the observed gap or the previous record. For an earlier driver one may substitute the previous gap record for its unknown height, once the binary suffix has enough mass to cover that record; at most the last 119 positions were needed to reach that threshold in this replay, counting a harmless one-position allowance. This supplies a finite target for any analytic proof, not a claim that the two inequalities persist.

Neither the earlier all-ones wall nor primality of the prefix labels alone forces the suffix condition. For the skipped-prime prefix (2,3,5,7,11,17,23,29), all existing wall heights are 1, and its successive interior right-edge drivers for the next trial are (6,0,0,2,0,0). The first driver dominates its suffix by 4, and trial x=0 already gives apex 3; the preceding addition of 29 was not a gap record. The virtual zero is part of the radius test, not a positive prime gap. Earlier thresholds based on a supplied mod-8 chart or on a one-pass pullback address different observers: [last forced fold](https://github.com/eliottcassidy2000/math/blob/9d96e606aaf9c55e39055873448d6d59d4a4027b/research/weil_gilbreath_last_forced_fold_apex_ceiling_and_interval_fibers_20261214.md), [exact pullback radius](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md).

Archive moves: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/same-address-descent) tracks the exact additive word after the last branch; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) asks for an attained maximum rather than an upper estimate; [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging) counts costly exceptions by multiplicative growth of the tail ledger.

## Replay (JavaScript)
```js
const scan = (N)=>{
 const cap=1300000,c=new Uint8Array(cap+1),p=[];
 for(let n=2;n<=cap&&p.length<N+2;n++)if(!c[n]){
   p.push(n);if(n*n<=cap)for(let j=n*n;j<=cap;j+=n)c[j]=1;
 }
 let A=new Int32Array(N+2), B=new Int32Array(N+2),prevMax=1; A[0]=1;
 const out={N,P:p.at(-1),hist:{},exceptions:[],records:0,minActual:[Infinity],minRecord:[Infinity],minPredictive:[Infinity],minPastCapAtNonrecord:[Infinity],firstSumBelowPast:null,maxDominant:0,binaryFails:[],binaryDominanceFails:0,earlyDominantFails:0,binaryRecordFails:[],tailMax:0,tailSmallest:Infinity};
 for(let n=1;n<=N;n++){
   const g=p[n+1]-p[n];
   let S=0, C=0, indices=[],binary=0, bd=false, stop=-1;
   for(let t=n-2;t>=0;t--){
      if(A[t]>S+2){C++;indices.push([t,A[t],S]);}if(A[t]>binary+2)bd=true;binary+=A[t]&2;S+=A[t];if(stop<0&&binary+2>=prevMax)stop=t;
   }
   out.hist[C]=(out.hist[C]||0)+1;out.maxDominant=Math.max(out.maxDominant,C);
   if(C&&out.exceptions.length<8)out.exceptions.push([n,indices,g,S]);
   const rec=g>prevMax;if(bd)out.binaryDominanceFails++;if(binary+2<g){if(out.binaryFails.length<20)out.binaryFails.push([n,g,binary]);if(rec)out.binaryRecordFails.push([n,g,binary]);}out.tailMax=Math.max(out.tailMax,n-1-stop);out.tailSmallest=Math.min(out.tailSmallest,binary);
   if(rec)out.records++;
   if(S+2-g<out.minActual[0])out.minActual=[S+2-g,n,g,S];
   if(rec&&S+2-g<out.minRecord[0])out.minRecord=[S+2-g,n,g,S];
   if(S+2-prevMax<out.minPredictive[0])out.minPredictive=[S+2-prevMax,n,g,S,prevMax];
   if(!rec&&S+2-prevMax<out.minPastCapAtNonrecord[0])out.minPastCapAtNonrecord=[S+2-prevMax,n,g,S,prevMax];
   if(S+2<prevMax&&!out.firstSumBelowPast)out.firstSumBelowPast=[n,g,S,prevMax];
   B[0]=g;for(let t=0;t<n;t++)B[t+1]=Math.abs(B[t]-A[t]);
   if(B[n]!==1)throw Error("actual wall");
   prevMax=Math.max(prevMax,g);[A,B]=[B,A];
 }
 return out;
};
const r=scan(16384);
if(JSON.stringify(r)!==JSON.stringify({"N":16384,"P":180533,"hist":{"0":16384},"exceptions":[],"records":14,"minActual":[0,1,2,0],"minRecord":[0,1,2,0],"minPredictive":[1,1,2,0,1],"minPastCapAtNonrecord":[2,2,2,2,2],"firstSumBelowPast":null,"maxDominant":0,"binaryFails":[],"binaryDominanceFails":0,"earlyDominantFails":0,"binaryRecordFails":[],"tailMax":119,"tailSmallest":0}))throw Error("suffix census");
```
