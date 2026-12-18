# Five row-one flips still have the sharp cutoff 87

The fourth-flip admissible witness at 87 and the [six-flip witness at 102](./gilbreath-six-flips-three-paired-seams-depth-102.md) are separated by a sharp global budget: **five flips do not reach depth 88** in the prescribed inverse family. This holds for admissibility and for actual increasing prime tapes, allowing the small sieve primes as early labels. The witness at 87 remains admissible only.

A flat extension of the [four-flip extinction proof](./gilbreath-four-row-one-flips-sharp-infinite-depth-87.md) does not close all phases. The five-prime wheel plus the relative 17-mask extinguishes 119 starting phases mod 120 by move 146. Phase 74 alone remains live through move 250 in this relaxed modular model. Instead of buying another prime on every phase, add a named relative 19-mask only on that phase. The combined clock is mod 360. The three refinements 74,194,314 die at moves 90,104,108 respectively. All larger depths in the old exceptional phase are therefore impossible: its first depth above 87 is 194, and even allowing all seven possible odd sieve-prime labels through 19 at the left end leaves at least 186 right-end moves. No assumption is made that the 17-only relaxed phase is immortal.

On all other phases the original 17-mask and the at-most-three small-prime exceptions apply. The only depths above 87 that need exact checking are:

    88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 101, 102, 103, 104, 105, 107, 113, 115, 118, 127, 134.

Their positive marked exception-tolerant path counts are

    4628, 7321, 9397, 8192, 10024, 10064, 8584, 5560, 3752, 4672, 8148, 3688, 6084, 1252, 3632, 5472, 1462, 2624, 1408, 438, 2256, 744.

The exact [least-label obstruction audit](./gilbreath-two-lower-flips-small-prime-exceptions-cutoff-72.md) eliminates all 109,402 paths. Each candidate allows equality of a label to a sieve prime. This audit allows actual primes as well as rejecting any fully admissible template.

## Replay

Take chase from the [periodic two-flip note](./gilbreath-two-lower-flips-sharp-infinite-cutoff-depth-72.md), use b<5, and run all 120 phases through move 250. The following verifies the six-prime projection and the exact small-tail audit, using the unchanged exc and poss from the exception note.

```js
const a=Array.from({length:120},(_,d)=>chase(d,250));
if(a.flatMap((r,d)=>r.tail.at(-1)?[d]:[]).join()!=="74")throw Error("exceptional phase");
if(Math.max(...a.flatMap((r,d)=>d===74?[]:[r.stop]))!==146)throw Error("finite phases");
let ds=[],counts=[];
for(let d=88;d<=149;d++)if(a[d%120].stop>d-4){
 ds.push(d);const A=exc(d,5);counts.push(A.length);
 if(poss(d,A).length)throw Error("surviving translation "+d);
}
if(ds.join()!=="88,89,90,91,92,93,94,95,96,97,98,101,102,103,104,105,107,113,115,118,127,134"||counts.join()!=="4628,7321,9397,8192,10024,10064,8584,5560,3752,4672,8148,3688,6084,1252,3632,5472,1462,2624,1408,438,2256,744")throw Error("finite audit");
```

Here is the full targeted refinement for the one surviving phase; the extra coordinate is never needed elsewhere.

```js
function chase(d,steps=300,check17=true){
const M=15015,p=17, P=360;
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1);
let w=[1],v=[1],vv=[1];for(let i=1;i<P;i++){w.push(w.at(-1)*2%M);v.push(v.at(-1)*2%p);vv.push(vv.at(-1)*2%19);}
const clamp=(x,m)=>(x%m+m)%m;
let A=[],H=(w[d]+1)%M,K=(v[d]+1)%p,L=(vv[d]+1)%19;
for(let x=0;x<M;x++)if(u[x]&&u[(x+2*H)%M])A.push([x,H,0,0,0,K,0,1|(1<<(2*K%p)),0,L,0,1|(1<<(2*L%19))]);
let sizes=[A.length];
for(let j=1;j<=steps;j++){
 let B=[],e=(d-j+P*(1+Math.floor(j/P)))%P,W=w[e],V=v[e],VV=vv[e];
 for(let [x,h,D,b,s,k,E,mask,S,K,EE,mask19] of A)for(let t of [-1,1]){
   let g=clamp(h+t*(W+D),M),y=clamp(x-2*g,M);if(!u[y])continue;
   let l=clamp(k+t*(V+E),p),r=clamp(s-2*l,p),q=mask|1<<r;
   if(check17&&q===131071)continue; const ll=clamp(K+t*(VV+EE),19),rr=clamp(S-2*ll,19),qq=mask19|1<<rr; if(qq===524287)continue;
   B.push([y,g,D,b,r,l,E,q,rr,ll,EE,qq]);
   if(b<5)B.push([y,g,(D+W)%M,b+1,r,l,(E+V)%p,q,rr,ll,(EE+VV)%19,qq]);
 }
 A=B;sizes.push(A.length);
 if(!A.length || A.length>3e6)break;
}
return {stop:sizes.length-1,tail:sizes.slice(-5),max:Math.max(...sizes)};
}
if([74,194,314].map(d=>chase(d,250).stop).join()!=="90,104,108")throw Error("19 refinement");
```

Thus **six is the minimum budget to get past 87**; the two-pair and three-pair witness rungs are separated by a genuine exclusion, not by the previous finite search cutoff at 115. This is not a bound on arbitrary inverse rows or unrestricted Gilbreath trajectories.
