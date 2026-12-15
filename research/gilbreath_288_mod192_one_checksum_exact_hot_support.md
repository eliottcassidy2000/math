# At the 288 gap, one two-gap checksum keeps 543 of 545 raw lifts

Use ordinary absolute differences with the prime row at depth zero. Put offset zero at the lower prime 1294268491 of the 288-gap pair. On raw offsets −265 through +280, retain **only the two exterior labels** 1294262603 and 1294274771 and the ordered residues mod **192**. In this window the 288 gap is the only gap ≥192, and it is less than 384. Thus the whole raw lift fiber consists of assigning one unit of 192 to any one of the 545 gaps. The actual tape assigns it to the gap ending at +1. No primality or wheel conditions are imposed on alternative labels.

**Exact hot-support criterion.** On all supported cells at depths 245–264, 543 lifts never create a hot cell (>4) where the reference is cold. Of those, the reference is the sole lift with any hot cell: all 542 others are already cap four over this entire band. The only two failing placements assign the spare unit to gaps ending at **−135 or +104**. They produce respectively heights 14 at (−7,245) and 28 at (+104,245), both cold on the reference. Consequently the sum of those two raw gap lengths gives a single exact checksum: subtract the reference sum, divide by 192, and keep zero mod 2. This admits precisely all 543 non-increasing hot-support lifts. The comparison preserves any guard valid on the reference within this band, without requiring exact heights or a separate folded mark. It is not a claim about every possible guard if new hot support is allowed.

**Wheel-only alternative.** Two named nondivisibility checks mod 5 (raw labels at −131 and +99) keep exactly 230 lifts, all passing. In the left failure the −131 label would be 1294265845; in the right failure the +99 label would be 1294270325. A single named primality or divisibility observation cannot veto both failing alternatives: their changed-label intervals lie on opposite sides of the gap. In the two-check mod-five menu the chosen slots are the furthest from the donor amongst those rejecting each nearest failure, hence maximize the retained span interval. This shows exactly what is gained by comparing two *gaps* rather than inspecting one raw label.

This is an arithmetic certificate on one actual prime fixture with synthetic alternatives, not a universal prime-gap cap or a bound at the wall anchored at 2. Contrast the [small-modulus three-cap certificate](https://github.com/eliottcassidy2000/math/blob/f6e14e56ff28fc3b93db8dcee58ccc4f5ba96d12/research/gilbreath_288_mod68_three_caps_two_anchor_certificate.md), which uses more wheel checks and allows multiple slack units.

## Replay
```js

const P=[],x0=1294268491;
for(let n=x0-16000;n<=x0+18000;n+=2){let p=3;while(p*p<=n&&n%p)p+=2;if(p*p>n)P.push(n)}

const k=P.indexOf(1294268491),a=P.slice(k-265,k+281);
if(a[0]!==1294262603||a.at(-1)!==1294274771||a.slice(1).filter((x,i)=>x-a[i]>=192).join()!=="1294268779")throw Error("prime inputs");
const r=((P=>{
const k=P.indexOf(1294268491),lo=-265,hi=280,A=P.slice(k+lo,k+hi+1),F=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i])),ref=[A];for(let d=1;d<=264;d++)ref.push(F(ref.at(-1)));
const Q=[5], W=0, T=[];
for(const M of [192]){
 const vars=[], good=[], bad=[], wfail=[...Array(3)].map(()=>new Set);
 for(let j=lo+1;j<=hi;j++){
  const l=j<=1?j:1,r=j<=1?0:j-1,step=j<=1?M:-M;
  // j endpoint of the recipient gap; middle labels shift by step.
  if(j!==1)for(let y=l;y<=r;y++)Q.forEach((q,i)=>{if((A[y-lo]+step)%q===0)wfail[i].add(j)});
  if(Q.slice(0,W).some((_,i)=>wfail[i].has(j)))continue;
  const x=Int16Array.from(ref[1]);x[1-lo-1]-=M;x[j-lo-1]+=M;let b=null,max=-1;
  for(let d=2;d<=264;d++){for(let p=0;p<x.length-d+1;p++)x[p]=Math.abs(x[p+1]-x[p]);if(d>=245)for(let p=0;p<x.length-d+1;p++){const end=lo+d+p;if(end<lo+d||end>hi)continue;
   if(x[p]>4&&ref[d][p]<=4&&!b)b=[end,d,x[p]];
   if(x[p]>4)max=Math.max(max,d);
  }}
  if(b)bad.push([j,b]);else good.push([j,max]);
 }
 T.push({M, good,bad});
}
return T;
}))(P)[0];
if(r.good.length!==543||r.bad.map(x=>x[0]).join()!=="-135,104"||r.good.filter(([,h])=>h>=245).length!==1)throw Error("census");
if((P[k-131]+192)%5||(P[k+99]-192)%5||r.good.filter(([j])=>-131<j&&j<=99).length!==230)throw Error("wheel");
console.log(r.bad);
```
