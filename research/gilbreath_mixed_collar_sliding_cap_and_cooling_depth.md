# One three-bit certificate follows the fixed 248-gap collar across cuts

The [mixed-collar construction](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) has a width-19 cap-four test on starts at offset +43 from prime 191,913,031, at depth 172. In its synthetic toggle model, write (a,b,c) for the flips at offsets +44,+48,+50. Its cap-four breach is exactly a=b=c=0. This note moves the cut across the **actual collar shape**, not through arbitrary appended values. The allowed flips are again independently 0↔4; only their all-zero setting is asserted to be prime-generated.

Regenerating the actual depth-172 entries at offsets +38 through +66, indexed by right endpoint, gives:
```
2,2,24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0,0
```
There are fourteen 0↔4 toggles. Across all 16,384 completions, the *entire* width-19 scan at depth 190 has only four possible breach positions: starts +38,+39,+42,+43. **All four heights agree**, with the common height vector (8,4,0,0,4,0,4,0) in order (a+2b+4c). Starts +40 and +41 have constant height 2, as does the one-site-right shift +44. Every other width-19 start through +48 is safe. Thus the same old conditional read at a distinguishes the two unresolved parent heights 6 and 10 for every affected cut: it selects all four late breaches or none of them.

There is a second consequence. The **first depth when every surviving cell of the whole 29-entry strip is at most four** is
```
199,190,187,185,190,187,190,187
```
in the same order. Once the whole row enters cap four it stays there, since |x−y|≤4 for x,y∈[0,4]. In particular the actual strip first enters at depth 199, and none of its eleven other toggle coordinates moves this date at fixed a,b,c. The old left height alone does not give the date: L=2 occurs at both 185 and 187. Both the joint width-19 cap report and the exact cooling depth need precisely three adaptive XORs in the worst case. Reading a,b,c suffices; either report can recognize the isolated event a=b=c=0, whose accepting indicator has Boolean degree three. Restricting all other toggles to zero makes this lower bound immediate, because every parity decision tree of depth two has degree at most two.

The [arbitrary-continuation result](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) needs extra bits. There is no contradiction: this result keeps the continuation inside a specified bounded patch. Neither claim gives a global cap, a return depth for all prime endpoints, or evidence that the allowed flips are attainable on another prime sequence.

## Standalone replay
```js
const p=191913031, lo=p-7000, hi=p+3500, bad=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++)
  for(let m=Math.ceil(lo/d)*d;m<=hi;m+=d) bad[m-lo]=1;
const primes=Array.from(bad).flatMap((v,i)=>v?[]:[lo+i]), k=primes.indexOf(p);
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const apex=x=>{while(x.length>1)x=D(x);return x[0];};
const z=Array.from({length:29},(_,i)=>apex(primes.slice(k+38+i-172,k+39+i)));
if(z.join()!=="2,2,24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0,0")
  throw Error("prime row");
const I=z.flatMap((v,i)=>v===4||v===0?[i]:[]);
if(I.length!==14||[0,2,3].map(j=>I[j]+38).join()!=="44,48,50")throw Error("marks");
const height=[8,4,0,0,4,0,4,0], cool=[199,190,187,185,190,187,190,187];
const hot=new Set([38,39,42,43]), const2=new Set([40,41,44]);
for(let m=0;m<2**I.length;m++){
  let x=z.slice(), first=0, code=(m&1)|((m>>1)&6);
  I.forEach((j,i)=>{if((m>>i)&1)x[j]=4-x[j];});
  for(let d=172;x.length;d++,x=D(x)){
    if(!first&&x.every(v=>v<=4)) first=d;
    if(d===190) for(let i=0;i<x.length;i++){
      let s=38+i,v=x[i];
      if(hot.has(s)?v!==height[code]:const2.has(s)?v!==2:v>4)
        throw Error("shifted apex "+[m,s,v]);
    }
  }
  if(first!==cool[code])throw Error("cooling "+[m,first]);
}
console.log("16384 completions passed");
```

## Joining the satellite without paying for it in the final cap certificate

Extend the depth-172 strip all the way to +115. Besides the main patch the only raw entries above four are at +96,+97,+104,+105,+106,+107. The [three-switch satellite test](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md) extends unchanged to all 1,024 completions of offsets +94 through +115: its first cap-four depth is 176 if +108 stays at 0, 174 if (+95,+98,+108)=(4,4,4), and 175 otherwise. The seven other allowed toggles do not affect this depth. In particular changing +98 alone moves an early local breach but leaves the whole satellite's cooling date at 176.

The exact cooling date of the **joined 78-entry strip** is still the main patch's date. This is not inferred from two separate cap dates: the following cone check includes every window crossing the intervening cold strip. For each of the four possible cooling dates, check every cone of that depth whose base includes an initial entry above four; any other cone is automatically safe. On every compatible completion with predicted main cooling at or before that depth the cone passes. A strictly earlier date is impossible because the original main strip is a subtriangle. The calculation needs 370,016 local completions, without enumerating all simultaneous full-strip assignments.

If both cooling dates themselves must be reported, their joint clean adaptive XOR price is **six**, not three. Each depends on three separate marks. On the restriction where all other toggles are zero, the event (joined date, satellite date)=(199,174) is exactly one of the 64 combinations of the six marks. Its degree is six, so fewer than six parity reads cannot report both dates. The last global cap and an early local handoff are genuinely different outputs.

Append to the preceding replay:
```js
const end=115, wide=Array.from({length:end-37},(_,i)=>
  apex(primes.slice(k+38+i-172,k+39+i)));
const sat=wide.slice(94-38), J=sat.flatMap((v,i)=>v===0||v===4?[i]:[]);
if(J.length!==10)throw Error("satellite marks");
for(let m=0;m<2**J.length;m++){
  let y=sat.slice(), first=172;
  J.forEach((j,i)=>{if((m>>i)&1)y[j]=4-y[j];});
  const want=y[108-94]===0?176:y[95-94]===4&&y[98-94]===4?174:175;
  while(y.some(v=>v>4)){++first;y=D(y);}
  if(first!==want)throw Error("satellite date");
}
const exposed=wide.flatMap((v,i)=>v>4?[i+38]:[]), marks=[44,48,50];
function hotApex(x){
  for(let n=x.length;n>1;n--){
    let top=0;
    for(let i=0;i<n-1;i++){x[i]=Math.abs(x[i+1]-x[i]);top=Math.max(top,x[i]);}
    if(top<=4)return false;
  }
  return x[0]>4;
}
let checks=0;
for(const d of [185,187,190,199]){
  const w=d-171;
  for(let s=38;s+w<=end+1;s++){
    if(!exposed.some(h=>s<=h&&h<s+w))continue;
    const row=wide.slice(s-38,s-38+w);
    const K=row.flatMap((v,i)=>v===0||v===4?[i]:[]);
    for(let m=0;m<2**K.length;m++){
      const x=Uint8Array.from(row);let code=0;
      K.forEach((j,i)=>{if((m>>i)&1){
        x[j]=4-x[j]; const g=marks.indexOf(s+j); if(g>=0)code|=1<<g;
      }});
      // An absent main mark may have either value in the full completion.
      const ready=cool.some((value,c)=>value<=d&&marks.every((m,j)=>
        !(s<=m&&m<s+w)||((code>>j)&1)===((c>>j)&1)));
      const hot=hotApex(x);checks++;
      if(ready&&hot)throw Error("joined date "+[d,s,m]);
    }
  }
}
if(checks!==370016)throw Error("cone coverage");
```
