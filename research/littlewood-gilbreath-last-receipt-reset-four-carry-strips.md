# Four adjacent carries certify the last Gilbreath receipt reset

At **1,965,289**, the remaining unsettled anchor in the [21-anchor synchronization audit](https://github.com/eliottcassidy2000/math/blob/b853ab0753fdb9ebe34d362963c98a1c1337d7bc/research/littlewood-gilbreath-receipt-synchronization-column-transfer.md), keep the ordered old parity edge and every old last-height crossing. There are about 4.8×10^46 compatible independent integer lifts. Feed them all the same actual future half-gaps. **Every lift gives the identical entire edge by append 76, at prime 1,966,399.** The earlier witness still differs at append 50, so the exact time is in **[51,76]**; 76 is a certified upper bound, not an asserted optimum.

Consequently all 21 named anchors eventually synchronize on their supplied actual continuations. The twenty other exact times are 0–29. The alternative incoming lifts are not claimed to be distinct prime histories, and an arbitrary future gap word need not synchronize them. The finite result does not make the skyline autonomous.

## The strip relaxation

At depth d let C_j denote the current carry on the edge after the j-th append. Depth zero consists of the actual incoming half-gaps, one for each append. The exact column update is
```
C'_1 = |C_1 − x|,             x in the independent old-height domain D_d,
C'_j = |C_j − C_(j−1)|        for j>=2.
```
This is the [usual absolute-difference recurrence](https://doi.org/10.1090/S0025-5718-1993-1182247-7) on the named edge. Storing the whole tuple exactly proved twenty anchors, but at the last one even a horizon of eight appends exceeded 100,000 reachable columns early in the sweep.

Instead, for each position retain a relation of allowed consecutive w-tuples across *append times*. At zero it is a singleton. To update the first tuple, take its whole current relation and feed each x in D_d. For each later tuple, join its current relation with the one immediately preceding it on their shared w−1 entries; apply the w adjacent absolute differences to the joined (w+1)-tuple. No global assignment of the joins is required, so this is an **outer** bound. Inductively every real lift remains in every appropriate relation at all depths. It follows that singleton coordinate projections at each depth certify equality of the corresponding entire edge. At the end of the checked prefix the old edge is binary and all retained values are already binary, so the fixed common parity proves agreement at all omitted depths. The [21-receipt audit](https://github.com/eliottcassidy2000/math/blob/5a1dd82248641590d03cfe46eac4f2a4b3884c95/research/hardy-gilbreath-two-register-handoff-21-prime-receipts.md) supplies the exact last-nonbinary locations of the true incoming edges used in that tail step.

At the last anchor, width **4** suffices. The largest relation has **10,351** tuples and all relations have become binary by depth **166**. For the first touching anchor, 353,917, width **3** already proves its sharp 20-step bound with at most **72** tuples in a relation, using local correlations from the start instead of enumerating lifts. Independent one-cell intervals do not certify that bound at append 20, as the [correlation audit](https://github.com/eliottcassidy2000/math/blob/e06f74468afb395707e77b6327207dae72037d14/research/gilbreath-first-join-marginal-ghosts-and-exact-handoff.md) also shows.

This distinguishes a lossless whole-column register, an inexpensive marginal bound, and a sound intermediate certificate constructed by overlapping joint projections. A fixed strip width w has at most (B+1)^w entries in any relation when the old and supplied heights are bounded by B; the recursion cannot exceed the larger of its two nonnegative inputs. This finiteness does not say that a fixed w will certify every future prime handoff.

## Exact replay

```js
function strip(old,g,w){
 const k=g.length, L=[];
 old.forEach((h,j)=>{for(let u=2;u<=h;u++)L[u]=j;});
 const D=old.map((x,j)=>j>(L[2]??-1)?[x]:Array.from({length:1+Math.max(...L.flatMap((k,h)=>k>=j?[h]:[]))},(_,y)=>y).filter(y=>(x-y)%2===0&&L.every((k,h)=>(j!==k||y>=h)&&(k>=j||y<h))));
 let V=Array.from({length:k-w+1},(_,j)=>new Set([String.fromCharCode(...g.slice(j,j+w))]));
 const ever=Array(k).fill(false), z=new Uint16Array(w);let peak=1;
 for(let d=0;d<old.length;d++){
   let cold=d>(L[2]??-1);
   for(let j=0;j<V.length;j++){
     const first=V[j].values().next().value;
     for(const s of V[j])for(let l=0;l<w;l++){
       const t=s.charCodeAt(l);
       if(t!==first.charCodeAt(l))ever[j+l]=true;
       if(t>1)cold=false;
     }
   }
   if(cold)return {d,peak,sync:ever.indexOf(false)+1};
   const W=[];
   for(let j=0;j<V.length;j++){
    const U=new Set();
    if(j===0){
      for(const s of V[j])for(const x of D[d]){
        z[0]=Math.abs(s.charCodeAt(0)-x);
        for(let l=1;l<w;l++)z[l]=Math.abs(s.charCodeAt(l)-s.charCodeAt(l-1));
        U.add(String.fromCharCode(...z));
      }
    }else{
      const M=new Map();
      for(const s of V[j-1]){
        const rest=s.slice(1), x=s.charCodeAt(0), A=M.get(rest)??[];
        A.push(x);M.set(rest,A);
      }
      for(const s of V[j]){
        const A=M.get(s.slice(0,w-1));
        if(!A)continue;
        for(let l=1;l<w;l++)z[l]=Math.abs(s.charCodeAt(l)-s.charCodeAt(l-1));
        for(const x of A){
          z[0]=Math.abs(s.charCodeAt(0)-x);
          U.add(String.fromCharCode(...z));
        }
      }
    }
    if(!U.size)throw Error('empty');
    peak=Math.max(peak,U.size);W.push(U);
   }
   V=W;
 }
 throw Error("uncertified tail");
}
const jobs=new Map([[353917,[20,3,20,72,29]], [1965289,[76,4,76,10351,166]]]);
const sieve=new Uint8Array(1966401), p=[];
for(let n=2;n<sieve.length;n++)if(!sieve[n]){
 if(n>2)p.push(n);
 if(n*n<sieve.length)for(let q=n*n;q<sieve.length;q+=n)sieve[q]=1;
}
let a=new Uint16Array(256),b=new Uint16Array(256);
for(let i=1;i<p.length;i++){
 b[0]=(p[i]-p[i-1])/2;
 for(let j=1;j<Math.min(i,a.length);j++)b[j]=Math.abs(b[j-1]-a[j-1]);
 [a,b]=[b,a];
 if(!jobs.has(p[i]))continue;
 const [T,w,expected]=jobs.get(p[i]);
 const g=p.slice(i+1,i+T+1).map((v,j)=>(v-p[i+j])/2);
 const result=strip(Array.from(a),g,w);
 if(result.sync!==expected)throw Error(JSON.stringify([p[i],result]));
 console.log(p[i],result,"at",p[i+result.sync]);
}

```
