# Uniform two-append Gilbreath rectangle with width 163

[Hadamard’s matching proof](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md) uses 209 old right-edge entries for its uniform two-append cap. On the same first million actual prefixes, the rectangle can be certified using **only 163 old entries**: first hypothetical half-gap at most 77 and inside the old aperture, second independently from 1 up to the actual second next half-gap. The first 146 values can be read exactly; the remaining 17 need only parity because the old edge is already binary there. This is a finite proof, not prime renewal.

## Couple the first height to its own payment

Use the matching test as a fast path. Where it fails, keep the entering height rather than minimizing away the intermediate edge. There are only 77 allowed first values. For each x, compute y₀=x and y_(i+1)=|y_i−d_i| from the named old prefix. Inspecting w old entries gives w+1 intermediate entries. They furnish a lower bound on the intermediate total and, separately for each index, on its suffix payment. This costs no second-fold searches for long edges.

The old edge is binary at every i≥146 by a moving-front induction: if the preceding edge is binary there and the current entry at 146 is binary, all later entries stay binary. Hence after the old last nonbinary index, for any hypothetical first input, y_i−y_(i+1)≤1. Such an index cannot overload, no matter how high y_i is; the final y_m is ≤1 by admission of x. It suffices to test the remaining overloadedness candidates against their own clipped suffix payments. The second entering interval is then paid by the same clipped intermediate edge. For old edges short enough to read in full, check the literal folds instead, which also handles the known tiny hole at zero.

## Bottleneck

The adaptive replay calls its direct branch successfully on 25 prefixes and has one increase in width, from 146 to 163. The old prefix ends at **7,743,223** and its next two actual half-gaps are 5 and 69. With the legitimate first hypothetical gap x=1, the clipped intermediate mass is 67 with 162 old drivers and 68 with 163. Therefore the last added driver pays the missing unit, and 162 cannot certify this rectangle by the clipped-mass rule alone. This is not an assertion that the second append fails on the actual longer edge.

The distinction from the exact Pascal-reserve work is that this test uses a shallow named nonbinary front and checks only the first height, rather than trying to certify a large fully independent future gap cube. It gives a second finite check of the same marked-seam principle: a large driver and its suffix payment have to be compared in the same state.

## Exact replay

```js
const Q=2**20,lim=17_000_000,S=new Uint8Array(lim+1);
for(let p=2;p*p<=lim;p++)if(!S[p])for(let j=p*p;j<=lim;j+=p)S[j]=1;
const P=[];for(let p=3;p<=lim&&P.length<Q+2;p+=2)if(!S[p])P.push(p);
const G=P.slice(1).map((p,i)=>(p-P[i])/2), A=new Int32Array(165), M=new Int32Array(212), Y=new Int32Array(212);
let best=146, direct=0, oldest=new Int32Array(250), records=[];
function safe(n,w,second,firstMax,hot){
 const l=Math.min(n,w);M[l]=M[l+1]=0;
 for(let i=l-1;i>=0;i--)M[i]=Math.max(M[i+1],A[i]+M[i+2]);
 let yes=second<=1+M[0];for(let i=0;i<hot&&yes;i++)if(A[i]>1&&A[i]>1+M[i+2])yes=false;
 if(yes)return 0;
 let cap=firstMax;if(n<=w){let s=1;for(let i=0;i<n;i++)s+=A[i];cap=Math.min(cap,s);}
 for(let x=1;x<=cap;x++){
   Y[0]=x;for(let i=1;i<=l;i++)Y[i]=Math.abs(Y[i-1]-A[i-1]);
   if(n<=w){
    if(Y[n]>1)continue;
    for(let z=1;z<=second;z++){let v=z;for(let i=0;i<=n;i++)v=Math.abs(v-Y[i]);if(v>1)return 2;}
   }else{
    let s=Y[l];
    for(let i=l-1;i>=0;i--){if(i<hot&&A[i]>1&&Y[i]>s+1)return 2;s+=Y[i];}
    if(second>s+1)return 2;
   }
 }
 return 1;
}
let maxHot=0;
for(let n=0;n<Q;n++){
 const second=G[n+1];let h=0;
 for(let i=0;i<Math.min(n,146);i++)if(A[i]>1)h=i+1;
 if(Math.min(n,146)===146&&A[146]>1)throw Error("not binary");
 maxHot=Math.max(maxHot,h);
 let a=safe(n,best,second,77,h);
 if(a===2){const old=best;while((a=safe(n,++best,second,77,h))===2){if(best>164)throw Error("beyond matching");}records.push([P[n],old,best,G[n],second]);}
 if(a===1)direct++;
 let x=G[n];for(let i=0;i<=Math.min(n,164);i++){const v=A[i];A[i]=x;x=Math.abs(x-v);}
}
console.log({best,direct,records,maxHot});
if(best!==163||maxHot!==146||direct!==25||JSON.stringify(records)!=="[[7743223,146,163,5,69]]")throw Error("unexpected scan record");
const prefix=7743223;
if(P.indexOf(prefix)<0)throw Error("missing bottleneck");

```
