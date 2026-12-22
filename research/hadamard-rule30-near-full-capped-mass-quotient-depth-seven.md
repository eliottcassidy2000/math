# Exact capped-mass quotient for fixed Rule30 defect; depth seven first width 48

The [depth-six 4094 certificate](https://github.com/eliottcassidy2000/math/blob/dc1409577919c74beebf96e2435c2827936d1225/research/hadamard-rule30-depth-six-near-full-4094-sharp-width-41.md) uses the entire multiplicity vector. There is a stronger **lossless quotient for any fixed deficit D**: cap each state mass at D+1. Merges commute exactly with that cap, because min(D+1,a+b)=min(D+1,min(D+1,a)+min(D+1,b)). The total true mass is fixed, 4^k. A terminal vector has deficit D iff the sum of its *capped* masses outside state 0 equals D; any uncapped mass greater than D outside state0 would contradict this. Thus the entire accept/reject language for near-full target is preserved, not just an upper bound. A subset-sum of capped positive groups equal to D is a necessary continuation condition and can additionally prune.

This gives considerably smaller exact searches at depths4,5,6 and a new depth-seven success, **16382 first at width 48**:
```
100000111000110110000001110100101011111001111011
```
All 16,382 actual, distinct prehistories independently verified by literal inverse recursion and forward iteration. Layer sizes 1,4,16,64,256,1024,4096,16382; four first-preimage branches (4096,4096,4094,4096). Deficit-two first widths at k4,5,6,7 are 29,33,41,48.

| k | first hit popped state index | retained states discovered | rejected successor edges |
|---|---:|---:|---:|
|4|486|520|260|
|5|7056|8592|2988|
|6|31306|36734|12716|
|7|918898|1101026|354856|

Exact BFS with compact strings of sparse (state,capped mass) pairs. No memory-based pruning below the hit. Unlike full multiplicity, the cap uses one of only four values (0,1,2,3) for each stack state at D=2; this is analogous to a marked boundary register retaining the exact deficit budget rather than the whole inventory.

```js
function first(k,D,capStates=1200000){
 let N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),I0=new Uint8Array(N);
 for(let u=0;u<N;u++){
  let pref=[],s=0;
  for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}
  I0[s]=Math.min(D+1,I0[s]+1);
 }
 let T=[new Uint32Array(N),new Uint32Array(N)];
 for(let y=0;y<2;y++)for(let s=0;s<N;s++){
  let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t
 }
 let z=[];for(let s=0;s<N;s++)if(I0[s])z.push(s,I0[s]);
 let key=a=>String.fromCharCode(...a),S=[key(z)],I=new Set(S),P=new Int32Array(capStates),Y=new Uint8Array(capStates),pruned=0;
 P[0]=-1;let V=new Uint8Array(N);
 for(let head=0;head<S.length;head++){
  let a=S[head];
  for(let y=0;y<2;y++){
   let touched=[];for(let j=0;j<a.length;j+=2){let t=T[y][a.charCodeAt(j)];if(!V[t])touched.push(t);V[t]=Math.min(D+1,V[t]+a.charCodeAt(j+1))}
   let complement=0;for(let t of touched)if(t!==0)complement+=V[t];
   if(complement===D){
    let bits=[y],h=head;while(P[h]>=0){bits.push(Y[h]);h=P[h]}
    return {word:bits.reverse().join(""),head,retained:S.length,pruned};
   }
   let possible=1;for(let t of touched)if(V[t]<=D)possible|=(possible<<V[t])&((1<<(D+1))-1);
   if(!(possible>>D&1)){pruned++;for(let t of touched)V[t]=0;continue}
   touched.sort((x,y)=>x-y);let z=[];for(let t of touched){z.push(t,V[t]);V[t]=0}
   let zk=key(z);if(!I.has(zk)){if(S.length===capStates)throw Error("search cap");I.add(zk);P[S.length]=head;Y[S.length]=y;S.push(zk)}
  }
 }
 return null;
}
let expected=[[4,29,486,520,260],[5,33,7056,8592,2988],[6,41,31306,36734,12716],[7,48,918898,1101026,354856]];
for(let [k,w,h,n,p] of expected){
 let r=first(k,2);if(r.word.length!==w||r.head!==h||r.retained!==n||r.pruned!==p)throw Error("capped BFS");
}
```

The code's bitset and character packing are constrained to small D and k<=8; the cap-commutation theorem holds without those restrictions. Independent inverse and forward checking uses the previous note's function with k=7 and the explicit word. No claim about larger deficits, arbitrary depth existence, or central-column prizes.
