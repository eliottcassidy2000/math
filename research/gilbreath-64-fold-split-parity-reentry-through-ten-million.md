# Nine genuine reentries beyond the parity-specific 64-fold cap

For each genuine consecutive-prime endpoint through 10,000,000 with the preceding 64-fold window available, define F_c(x)=|x−c| on normalized half-gaps, and let F be the chronological composition of the 64 known right-edge folds. The two target outputs F(0),F(1) always differ by one. An actual gap g in half-gap units can be merged with its parity representative precisely when F(g)=F(g mod 2).

The prospective unsplit cap is the last A for which F([0,A]∩Z) has size two. This includes 664,332 of 664,513 true gaps. Outside it, 23 true gaps still merge by the same 64 folds. Split them by allowing the input to run on the parity progression r,r+2,... only, and stop at the first escape within that progression. Exactly 14 of the 23 are absorbed by these longer parity-run certificates (seven of each parity), and nine are genuine reentries *after* a same-parity hole. The remaining 158 of the 181 outside the unsplit cap do not merge by 64.

Each fold maps a stride-two interval to a stride-two interval, including for singleton input: the largest endpoint is the larger of the two endpoint distances; the smallest is the smaller endpoint distance if the center is outside, and otherwise the minimum allowed distance, either 0 or 1 according to parity. Thus singleton image is a monotone predicate on the endpoint index, and binary search is exact; an input greater than the sum of centers plus 2 exceeds the baseline image, since above the sum of all centers the map is just translation by minus that sum. The half-open interval restriction is unnecessary here; 0 serves only as an artificial parity reference, not a claim about actual prime gaps.

The nine rows (prime endpoint, true prime gap, unsplit cap, same-parity cap; all gap data in original units):
```text
1181443 18 4 2
3826219 40 6 4
3826297 16 2 0
3828857 30 4 2
5651749 22 8 6
8421463 24 8 8
8637701 48 26 24
8850869 68 46 44
9384523 16 4 4
```

This tests equality of folded states, not whether the two representative inputs finish at apex 1. Nor does it say anything about true gaps beyond the sieve. In particular, a single monotone cap per parity misses nine observed mergers.

## Reproduce (Node.js)

```js
console.log((() => {

const M=10_000_000, sieve=new Uint8Array(M+1),P=[];
for(let i=2;i<=M;i++)if(!sieve[i]){P.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)sieve[j]=1;}
const R=new Int32Array(65), a=new Uint16Array(64), count={}, small={}, worst=[], allRows=[];
let split=0, holes=0, splitOdd=0, splitEven=0, samples=[], tail=[]; let reentries=0,notEquivalent=0,largestReentry=0;let eligible=0, reset=0, prospective=0, uncoveredA=0,miss=0, oldmiss=0, maximum=0,nearest=null;
function W(A){let l=0,u=A;for(let j=0;j<64;j++){const c=a[j],v=Math.abs(l-c),w=Math.abs(u-c),z=(l<=c&&c<=u)?0:Math.min(v,w);u=Math.max(v,w);l=z;}return [l,u];}
for(let i=0;i<P.length-1;i++){
 let x=P[i];for(let d=0;d<=Math.min(i,64);d++){const old=R[d];R[d]=x;x=Math.abs(old-x);}
 if(i<65)continue;eligible++; let sum=0,A=0;for(let d=1;d<=64;d++){a[d-1]=R[d]/2;sum+=a[d-1];A=Math.max(A,a[d-1]);}
 const g=(P[i+1]-P[i])/2;let l=1,h=sum+2;while(l+1<h){const m=(l+h)>>1,[x,y]=W(m);if(y-x===1)l=m;else h=m;}
 const cap=l;maximum=Math.max(maximum,cap);count[cap]=(count[cap]??0)+1;for(const b of [8,12,16,20,24,32,40,48,64,80,96,128])if(cap>=b)small[b]=(small[b]??0)+1;
 if(cap>=g)prospective++;else{miss++;allRows.push([P[i],2*g,cap,A]);if(!nearest||g-cap>nearest[0])nearest=[g-cap,P[i],P[i+1],cap,A];}
 if(cap>=Math.max(A,g))reset++;else oldmiss++;
 if(cap<g&&cap>=A)uncoveredA++;
 
 let out0=0,out1=1;for(const c of a){out0=Math.abs(out0-c);out1=Math.abs(out1-c);}
 if(Math.abs(out0-out1)!==1)throw Error("parity"); if(g>cap){
   const parity=g&1;
   function singleton(k){let lo=parity,hi=parity+2*k; for(const c of a){const v=Math.abs(lo-c),w=Math.abs(hi-c),t=(lo<=c&&c<=hi)?((lo-c)&1):Math.min(v,w);lo=t;hi=Math.max(v,w);}return lo===hi;}
   let lk=0,hk=sum+2;while(lk+1<hk){let m=(lk+hk)>>1;if(singleton(m))lk=m;else hk=m;}
   const cp=parity+2*lk;
   let y=g;for(const c of a)y=Math.abs(y-c);if(y===(g&1?out1:out0)){if(g<=cp){split++;if(g&1)splitOdd++;else splitEven++;}else{holes++;samples.push([P[i],2*g,2*cap,2*cp]);}reentries++;largestReentry=Math.max(largestReentry,g-cap);}else notEquivalent++;}
 if(i%1701===0){for(let c=0;c<=Math.min(sum+2,cap+2);c++){let x=c;for(let aa of a)x=Math.abs(x-aa);if((c<=cap)!==(x===(c&1?out1:out0))&&c<=cap)throw Error("map");}if(W(cap+1)[1]-W(cap+1)[0]===1)throw Error("boundary");}
}
return {split,holes,splitOdd,splitEven,samples,reentries,notEquivalent,largestReentry,eligible,reset,prospective,miss,oldmiss,maximum,small,nearest,uncoveredA,rows:allRows.slice(0,12)};

})());
```
