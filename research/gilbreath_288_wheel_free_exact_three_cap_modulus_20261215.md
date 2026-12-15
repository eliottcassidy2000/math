# Modulus 164 is the only ambiguous wheel-free three-cap certificate at the 288 gap

**FINITE-EXACT for one actual prime fixture and one specified predicate.** Use the [413 source slots −264…+148 at the 288 gap](https://github.com/eliottcassidy2000/math/blob/f6e14e56ff28fc3b93db8dcee58ccc4f5ba96d12/research/gilbreath_288_mod68_three_caps_two_anchor_certificate.md), about 1294268779. Retain only the two outer prime labels (1294262657 and 1294271569), strict increase, and the ordered residues modulo a positive even M. No wheel or interior anchor. The predicate is **simultaneous domination of the three actual columnwise last-hot-depth profiles** at caps 4, 6, 8 between depths 245 and 264. A passing chart therefore preserves every corresponding legal return profile on the contained strip. A failed domination test does not necessarily invalidate all optimal return profiles.

The exact answer for even M is **164, or any M at least 288**. At M≥288 the lift is unique. At M=164 it is not: all **412** raw lifts give just three depth-245 rows. The true row appears once, one alternate (put the slack at the raw gap ending +103) is already cap four, and a single cap-two row accounts for the remaining **410** lifts. So all three local templates of costs 147, 111, 91 are safe on this arithmetic fiber, without using any of the folded heights as inputs. The [250-gap wheel-free band](https://github.com/eliottcassidy2000/math/blob/522412605dcf17946c1893dd06915e7700e611e7/research/gilbreath-250-two-anchors-no-wheel-nonmonotone-modulus-band.md) has an interval of passing moduli; in contrast 164 is an **isolated** pass here.

## Exact one-unit classification and obstructions below it

The largest raw gap is 288 at ending offset 0; the largest different gap is 162 at +103. For 162≤M<288, the endpoint span leaves exactly one unit of quotient slack: all the other gaps are already their least positive representatives, and the donor's representative is 288−M. Hence one chooses precisely which of the 412 gaps receives that unit. At 164 the stated depth-245 check proves the predicate for every lift by the maximum bound for absolute differences. For any other even M in that band, placing the unit at some offset from `{+103,−136,−191,−212,−256,−260,−262}` creates a hot cell past at least one actual column deadline. For example, M=162 gives height 6 at (+124,246) for cap four, whereas M=166 gives height 10 at (+123,245) for cap six; both put the unit at +103.

For every even M≤160, instead transfer M *from* the gap at +103 *to* the donor. This preserves the entire ordered residue word and both outer labels and keeps the gaps positive. The cone ending +16 at depth 245 contains the donor but not the payer. The actual cone height there is 8, and the altered cone has height 8+M, violating the cap-eight profile in a formerly cold column. The replay checks every even M in this finite range. These witnesses are integer alternatives, not new prime windows.

This isolates a no-wheel modulus for a fixed local certificate. It does not assert that 164 is best if supplied a wheel, if only cap four is requested, if the exterior anchors change, or if the goal is an infinite bound.

## Standalone Node replay

```js
const {deepStrictEqual:eq,ok}=require("node:assert/strict");
const C=1294268779,L=C-18000,H=C+16000,Bs=new Uint8Array(H-L+1),s=new Uint8Array(Math.floor(Math.sqrt(H))+1);
for(let d=2;d<s.length;d++)if(!s[d]){
 for(let j=d*d;j<s.length;j+=d)s[j]=1;
 for(let j=Math.max(d*d,Math.ceil(L/d)*d);j<=H;j+=d)Bs[j-L]=1;
}
const P=[];for(let x=L|1;x<=H;x+=2)if(!Bs[x-L])P.push(x);
const j=P.indexOf(C), h=264, A=P.slice(j-h,j+149);
eq([A.length,A[0],A[h-1],A[h],A.at(-1)],[413,1294262657,1294268491,1294268779,1294271569]);
const B=A.slice(1).map((x,i)=>x-A[i]), N=B.length,caps=[4,6,8], hot=caps.map(()=>new Int16Array(A.length).fill(244));
function fold(x,n){for(let i=1;i<n;i++)x[i-1]=Math.abs(x[i]-x[i-1]);}
function run(B,visit){
 const x=Int32Array.from(B);
 for(let d=1;d<=264;d++){
  if(d>1)fold(x,N-d+2);
  if(d>=245){const y=visit(x,d);if(y)return y;}
 }
 return null;
}
run(B,(x,d)=>{for(let i=0;i<=N-d;i++)for(let c=0;c<3;c++)if(x[i]>caps[c])hot[c][i+d]=d;});
const shift=(M,k,s)=>{
 const x=B.slice();x[h-1]+=s*M;x[h-1+k]-=s*M;ok(x.every(v=>v>0));return x;
};
const first=(M,k,s)=>run(shift(M,k,s),(x,d)=>{
 for(let i=0;i<=N-d;i++)for(let c=0;c<3;c++)if(x[i]>caps[c]&&d>hot[c][i+d])return [d,i+d-h,x[i],caps[c]];
});
eq([B[h-1],B[h-1+103],Math.max(...B.filter((_,k)=>k!==h-1))],[288,162,162]);
for(let M=2;M<=160;M+=2)eq(first(M,103,1),[245,16,8+M,8]);
const controls=[103,-136,-191,-212,-256,-260,-262];
for(let M=162;M<=286;M+=2)if(M!==164)ok(controls.some(k=>first(M,k,-1)));
const seen=new Map();
for(let i=0;i<N;i++){
 const k=i-(h-1), x=shift(164,k,-1);
 const row=run(x,(v,d)=>d===245?Array.from(v.slice(0,N-d+1)):null),m=Math.max(...row);
 if(k===0)eq(m,30);else eq(m,k===103?4:2);
 seen.set(row.join(","),1+(seen.get(row.join(","))??0));
}
eq([...seen.values()].sort((a,b)=>a-b),[1,1,410]);
console.log("minimum even wheel-free three-cap hot-depth domination modulus: 164");
```
