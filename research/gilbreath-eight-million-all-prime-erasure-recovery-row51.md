# Dense one-prime erasures heal exactly by row 51

Combining [Hadamard's unmarked-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md) with the [all-erased-prime fixed-endpoint census](https://github.com/eliottcassidy2000/math/blob/c09d515c68a6b6a71260a8fc430d65c16f1432e7/research/gilbreath-eight-million-one-erased-prime-fixed-endpoint.md) yields a stronger raw-data theorem. For the dense bank testing all odd primes through floor((148948157+4·8388608)/3), after any one complete prime-test erasure, every surviving tape is already **identical to the actual entire row by depth 51**. This depth is sharp uniformly over erased test and tape. Row 51 may contain nonbinary entries; the assertion is exact recovery of the actual row, not binary stabilization before its actual sharp row 174.

Hadamard has shown the endpoint is forced without supplying it. The fixed-endpoint full census finds 73 erased-prime families admitting an alternate, 72 with exactly one alternate and p=17 with three. The independent single-power replacement scan below finds 74 distinct one-site replacements. Their candidates precisely exhaust the 72 single-path families and two of the three alternatives for p=17. Its powers 289 and 4913 replace positions 60 and 654 respectively; since their distance is 594, the combined tape is also valid and the affected cones are disjoint through row 51. Thus the 74 single replacements and their one p=17 combination give exactly 75 nonactual full tapes across every erased test. (The reference tape is common to all families.) The endpoint is not an extra observation in the resulting theorem.

The longest-lived alternative replaces P[3422576] by **57501889 = 7583²**. It still differs at depth 50, and agrees everywhere at depth 51. The next deepest alternatives, at primes 823 and 11197, heal at depth 50. Among the eight tests of the ordinary optimal panel, only 5,7,11 allow alternates, and their maximum healing depth is 44 (5^10). The full dense bank's uniform maximum is instead 51 because it includes the other possible erasures.

## Replay

The single-power census scans every odd prime power below the endpoint, tests both directions of an insertion/deletion move, and stops extending a candidate precisely when a required propagated coarse gap fails. Every valid candidate's full affected cone is compared against the actual cone at every depth, not only against a binary threshold. A cone of radius 174 contains all effects through row 174. The p=17 double is already covered by disjoint cones. This code reproduces the 74 candidates and the maximum depth 51; the cited short-block proof supplies the exhaustion against arbitrary correlated edits and the cited unmarked theorem supplies endpoint closure.

```js
const result=(()=>{
const N=8388608,limit=150000000,S=new Uint8Array((limit>>1)+1),P=new Int32Array(N+1);let j=0;
for(let p=3;p<limit&&j<P.length;p+=2)if(!S[p>>1]){P[j++]=p;if(p*p<limit)for(let v=p*p;v<limit;v+=2*p)S[v>>1]=1;}
if(j!==P.length)throw Error("sieve");
const bound=x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1);
const raw=k=>(P[k+1]-P[k])/2, allowed=(k,x,y)=>{let g=(y-x)/2,h=raw(k),l=bound(h);return g===l||(h>=3&&g===l+2);};
let powers=0,viable=0,bad=[],long=0,spanHist={},powerHist={},heal=[];
function test(c,base,i,j){
 const a=Math.min(i,j+1),b=i<=j?j:i;
 const value=k=>k<a||k>b?P[k]:i<=j?(k===j?c:P[k+1]):(k===j+1?c:P[k-1]);
 const g0=a-1,g1=b,lo=Math.max(0,g0-174),hi=Math.min(N,g1+175);
 const row=Array.from({length:hi-lo},(_,k)=>(value(lo+k+1)-value(lo+k))/2);
 const exact=Array.from({length:hi-lo},(_,k)=>raw(lo+k));let h=null;
 for(let t=1;t<=174;t++){
 for(let k=0;k<row.length-t;k++){row[k]=Math.abs(row[k]-row[k+1]);exact[k]=Math.abs(exact[k]-exact[k+1]);}
 if(h===null&&row.slice(0,row.length-t).every((v,k)=>v===exact[k]))h=t;
 }
 heal.push({c,base,i,j,h});
 const hot=[];for(let k=0;k<row.length-174;k++)if(row[k]>1)hot.push([lo+k,row[k]]);
 if(hot.length)bad.push({c,base,i,j,a,b,hot});
 viable++;long=Math.max(long,b-a+1);spanHist[b-a+1]=(spanHist[b-a+1]??0)+1;powerHist[base]=(powerHist[base]??0)+1;
}
for(let z=0;z<P.length&&P[z]*P[z]<P[N];z++){
 const p=P[z];for(let c=p*p;c<P[N];c*=p){
  powers++;let a=0,b=N;while(b-a>1){let m=(a+b)>>1;if(P[m]<c)a=m;else b=m;}let j=a;
  // Insert before deleting an original prime.
  for(let i=j+1;i<N;i++){
   const left=i===j+1?P[j]:i===j+2?c:P[i-2],right=i===j+1?c:P[i-1];
   if(!allowed(i-1,left,right))break;
   if(allowed(i,right,P[i+1]))test(c,p,i,j);
  }
  // Delete before inserting.
  for(let i=j;i>=1;i--){
   const left=i===j?c:P[i+1],right=i===j?P[j+1]:i===j-1?c:P[i+2];
   if(!allowed(i,left,right))break;
   if(allowed(i-1,P[i-1],left))test(c,p,i,j);
  }
 }
}
return {N,endpoint:P[N],powers,viable,long,spanHist,powerHist,bad,heal};})();
if(result.viable!==74||result.long!==1||result.bad.length||
 result.heal.some(z=>z.h===null)||Math.max(...result.heal.map(z=>z.h))!==51||
 result.heal.filter(z=>z.h===51).length!==1||
 result.heal.find(z=>z.h===51).c!==57501889||
 Math.max(...result.heal.filter(z=>[3,5,7,11,13,61,809,5897].includes(z.base)).map(z=>z.h))!==44)
 throw Error("sharp recovery");
```

This turns the difference between a late binary threshold and an early exact merge into a measured first-hit invariant. It connects the Gilbreath Young boundary, Collatz first-meeting versus first-descent distinctions, and the marked integral defect which can disappear earlier than the full ambient threshold. The result is finite, not an infinite-prime theorem.
