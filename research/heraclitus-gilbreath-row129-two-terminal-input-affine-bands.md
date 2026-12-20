# Row 129 with both terminal half-gaps unobserved

[Weil's one-input terminal parity fiber](https://github.com/eliottcassidy2000/math/blob/52a1f0a08654d2ac02bbea979dff7287e3ddb2e4/research/weil-gilbreath-row129-entire-terminal-parity-fiber.md) fixes prime ancestry through 80,420,117. Fix only through its preceding prime **80,420,113** instead and append any two positive integer half-gaps x,y with no primality predicate. Let F(x,y) be the new right-edge value at depth 129. The following is a complete exact slice description of F=1.

- For every 1≤x≤91 the admissible y are a single contiguous positive step-two interval, of parity x. In particular **all 1,755 even pairs** x∈{2,4,…,90}, y∈{2,4,…,78} are valid. Neither cap in that rectangle can be independently enlarged: (2,80) and (92,2) fail. The actual penultimate half-gap is x=2.
- For **every integer x≥92**, there are exactly **1,118** valid y in **65 disjoint step-two bands**. The band slopes are all odd integers 1,3,…,129. The first band is [x−42,x+42], the second [3x−54,3x+20], and the last [129x−7154,129x−7152]. Both endpoints are included. The code produces the exact intercepts of every band. This description is uniform beyond the breakpoint, not a finite scan to a large gap.
- At x=91 there are 2,294 admissible values, all odd from 1 to 4,587. At x=92 the count drops to 1,118. In particular the low-end behavior of one free final input cannot be propagated by dropping the preceding mark without controlling its magnitude.

These are synthetic edits to the terminal two inputs with a fixed *earlier* ancestry; there is no assertion that the resulting two endpoints are successive primes, and no extension to arbitrary earlier coarse histories.

## Backward receipt proof

Use the old right diagonal E from the common ancestry. Appending x creates the new diagonal with h₀=x and hᵢ₊₁=|hᵢ−Eᵢ|. The right-edge output of the final y is obtained by folding it around h₀,…,h₁₂₈. In reverse, a nonnegative height z after a fold at h gives predecessors h+z and, only if nonnegative, h−z. Begin the reverse pass at z=1. This includes all possible y without assuming an input cap.

The sum of E₀,…,E₁₂₇ is 89. Therefore for x≥92 none of the steps producing h₀,…,h₁₂₈ reflect, and hᵢ=x−Sᵢ, where Sᵢ is the corresponding prefix sum of E. Reverse using pairs (a,b) instead of values: a pair represents ax+b. At every reverse step all “keep or discard” signs are decided on the *whole ray* x≥92 by the slope and evaluation at 92. The replay asserts that there is no crossing of zero for any candidate branch. It then sorts the final lines at x=92 and checks weakly increasing slopes in that order and strictly positive separation for successive values. These checks certify that the order cannot change and different lines cannot collide anywhere on the ray. Across two distinct slopes even the separation at 92 is larger than two, and increases thereafter. Within a slope the intercepts always have spacing exactly two. These facts prove the 65-band law and its uniform cardinality.

```js
function prime(z){if(z%2===0)return z===2;for(let p=3;p*p<=z;p+=2)if(z%p===0)return false;return z>1;}
const P=[80420117];if(!prime(P[0]))throw Error("anchor");
for(let z=P[0]-2;P.length<141;z-=2)if(prime(z))P.push(z);
P.reverse();

const before=P.at(-2), actual=(P.at(-1)-before)/2;
if(before!==80420113||actual!==2)throw Error("anchor");
let a=P.slice(1,-1).map((p,i)=>(p-P[i])/2),E=[];
for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))E.push(a.at(-1));
const S=[0];for(let i=0;i<128;i++)S.push(S.at(-1)+E[i]);
if(S[128]!==89)throw Error("old charge");
function evalRow(x,y){
 let h=x;for(let i=0;i<129;i++){y=Math.abs(y-h);h=Math.abs(h-E[i]);}return y;
}
let caps=[];
for(let x=1;x<=91;x++){
 let h=x,C=[];for(let i=0;i<129;i++){C.push(h);h=Math.abs(h-E[i]);}
 let A=new Set([1]);for(let i=128;i>=0;i--){
  const N=new Set;for(const z of A){N.add(C[i]+z);if(C[i]>=z)N.add(C[i]-z);} A=N;
 }
 const v=[...A].filter(y=>y>0).sort((p,q)=>p-q);
 if(v[0]!==2-(x&1)||v.some((y,i)=>i&&y!==v[i-1]+2))throw Error("small interval");
 caps[x]=v.at(-1);
}
if(Math.min(...caps.filter((_,x)=>x%2===0))!==78||caps[2]!==78||
 caps[90]!==4458||caps[91]!==4587||evalRow(2,80)===1||evalRow(92,2)===1)throw Error("rectangle");
let A=new Map([["0,1",[0,1]]]);
for(let i=128;i>=0;i--){
 const N=new Map,add=(a,b)=>N.set([a,b].join(),[a,b]);
 for(const [a,b] of A.values()){
  add(1+a,b-S[i]);
  const u=1-a,v=-S[i]-b, z=92*u+v;
  if(z>=0&&u>=0)add(u,v);
  else if(!(z<0&&u<=0))throw Error("ray sign ambiguous");
 }
 A=N;
}
const val=([a,b])=>92*a+b;
const L=[...A.values()].sort((a,b)=>val(a)-val(b)), bands=[];
for(const [i,l] of L.entries()){
 if(val(l)<=0 || (i&&(l[0]<L[i-1][0]||val(l)<=val(L[i-1]))))throw Error("ray order");
 if(!i||l[0]!==L[i-1][0]){
  if(i&&val(l)-val(L[i-1])<=2)throw Error("band separation");
  bands.push([l[0],l[1],l[1]]);
 }else{
  if(l[1]!==L[i-1][1]+2)throw Error("band interior");
  bands.at(-1)[2]=l[1];
 }
}
if(L.length!==1118||bands.length!==65||bands.some((b,i)=>b[0]!==2*i+1)||
 bands[0].join()!=="1,-42,42"||bands[1].join()!=="3,-54,20"||
 bands.at(-1).join()!=="129,-7154,-7152")throw Error("band census");
console.log({caps,bands});
```
