# The late 248-gap satellite has an exact one-sum verdict at depth 174

Use the same consecutive-prime anchor k ending in 191,913,031 as the [main collar panel](https://github.com/eliottcassidy2000/math/blob/cd7c50b3f0c1846e02d6e9744b272ae57ea6f0a6/research/gilbreath_248_mixed_collar_two_interval_sums_and_exact_local_cooling.md). Use the depth-172 row with ending offsets 90 through 120. Vary only the 0/4 magnitudes at offsets 95,98,108, whose actual values are 0,4,0. These are synthetic height changes, not changed prime labels.

At depth 173 the panel has a breach at offset 104 regardless; its other potential breaches are at 96 iff height95=0, at 98 iff height98=0, and at 108 iff height108=0. At depth 174 the three possible cap-four breaches are at offsets 97,98,108, respectively and independently triggered by a zero at 95,98,108. All the indicated breach heights are 6. At depth 175 only the test at 108 remains, with the same condition. At depth 176 all eight completions are safe.

**Exactly one interval sum** decides the *whole* depth-174 panel: sum the raw heights on [95,108]. The eleven fixed sites contribute 42, so the sum is 54 iff the panel is safe. This contrasts with the mixed-sign early-collar test: the three safe alternatives here are all the same upper height 4, so exact addition does not cancel a changed mark against another. This count certifies the supplied height model only.

**Exactly two interval sums** decide the depth-174 and depth-175 verdicts jointly: use that sum and the singleton 108. For a one-read lower bound, an interval missing any of the three sites cannot distinguish the all-four completion from changing only the omitted site to zero. An interval containing all three cannot distinguish (0,4,4) and (4,4,0): their interval sums agree, but only the former passes at depth 175. Thus the pair of cut depths costs strictly more, despite each admitting a one-sum decision. On actual primes the panel first reaches cap four at depth 176. This neither supplies a return to the global shallow guard nor rules out other satellite packets.

## Replay
```js
(function(){

const S=191905001,T=191918001,p=[];
for(let x=S;x<=T;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const k=p.indexOf(191913031);if(p[k-1]!==191912783)throw Error('gap');
function row(lo,hi,dep){let A=p.slice(k+lo-dep,k+hi+1);for(let j=0;j<dep;j++)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A;}
function apex(A){while(A.length>1)A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));return A[0];}

const lo=90,hi=120,base=row(lo,hi,172),J=[95,98,108];
const hats=[[191914543,0],[191914561,4],[191914781,0]];
if(J.some((a,j)=>p[k+a]!==hats[j][0]||base[a-lo]!==hats[j][1]))throw Error('marked data');
function rs(m,d){
 let a=base.slice();J.forEach((a0,j)=>{if(m>>j&1)a[a0-lo]=4-a[a0-lo];});
 for(let z=172;z<d;z++)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 return a.flatMap((v,i)=>v>4?[lo+i+d-172]:[]);
}
function same(a,b){return a.join()===b.join();}
for(let m=0;m<8;m++){
 const A=m&1,B=m>>1&1,C=m>>2&1;
 if(!same(rs(m,173),[...(!A?[96]:[]),...(B?[98]:[]),104,...(!C?[108]:[])])||
    !same(rs(m,174),[...(!A?[97]:[]),...(B?[98]:[]),...(!C?[108]:[])])||
    !same(rs(m,175),!C?[108]:[])||rs(m,176).length)throw Error(m);
}
const initial=base.slice(95-lo,109-lo).reduce((s,v)=>s+v,0);
return {initial,max:initial+8,better:rs(5,174),actual175:rs(0,175)};
})()
```
