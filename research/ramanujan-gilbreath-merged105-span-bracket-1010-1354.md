# The merged mod-105 strict cubic-moment bracket is 1010–1354

At width seven, work in half-offset units and require the same original pins, first three exact moments, strictly identical complete comparison tape, different apices, and **one merged mod-105 histogram**. Require the union of the two candidate tuples to pass all prime wheels. The minimum half-span is in **[1010,1354]**, improving the [previous exclusion through 340](https://github.com/eliottcassidy2000/math/blob/3105d4772e55361793be0843f258bbcaded62441/research/gilbreath-width-seven-merged105-exclude340.md). The lower bound holds even if only each tape, rather than their union, must be admissible. The upper witness is
```
(0,196,417,537,807,972,1164,1354)
(0,196,447,492,837,957,1164,1354)
```
with apices 3 and 33. The common tape is `+-+-+- / ++--- / --+- / -++ / +- / +`. The twelve distinct half-offsets in the union occupy respectively 2,4,6,7 classes at 3,5,7,11; larger odd primes cannot be covered. Doubling the offsets makes the parity wheel automatic. This is not a pair of actual consecutive-prime windows.

## How the search avoids enumerating the full tapes

After removing the pinned offsets, the two quartets cannot share a root: their monic polynomials differ by a nonzero constant. Translate the combined minimum to zero, and put the side containing zero first. Write A=(0,a,b,c), with 0<a<b<c. A mod-105 matching gives a labeled B=(0,a,b,c)+105(e,f,g,d), with e>0 and all four displacements nonzero. Equality of the exact first moment makes e+f+g+d=0. Equality of the squares gives
```
fa+gb+dc = −105(e²+f²+g²+d²)/2.
```
At fixed displacement vector and a, eliminate c from the cubic-moment equation using this linear condition. What remains is a quadratic in b (including its possible linear and identically zero cases). Test its integer roots, reorder B, and keep equal strict internal signs and the small wheels on A. With maximum free spread 1005, this produces just eight normalized pairs, at spreads 555,690,777,916 (two each). A full span at most 1009 needs spread at most 1005 because there must be at least two positive gaps outside the free block on either side.

The necessary prefix test ignores the last gap entirely. For each free pair choose the distance b from the first pin to the combined free minimum and the distance c from the combined maximum to the penultimate pin. The two suffix cores are now known. Adding the shared initial gap a on the left, their left edge at each step is |h_k−v_k|, with h_k the known edge entry of the suffix core. On any interval of a the old left edge functions are affine of the same slope in {−1,1}. Split the interval by testing where both new comparisons are positive, or both negative, and update those two affine functions; discard zeros and opposite signs. Five steps exhaust the remaining comparisons in the six-gap prefix. No pair fits a prefix with a positive last gap in a total span at most 1009. For the two spread-555 pairs the first possible strict common prefix plus one unit for the last gap has spans 1058 and 1010; the other six cannot fit through 1009.

This uses the [CRT matching loss](https://github.com/eliottcassidy2000/abstract-structures/blob/3926be886a30ae1792bfda1a23f3bc727d70c895/abstract-concepts/gilbreath-ideal-moment-split-frontier-matching-loss.md) in the stronger form of a full labeled displacement vector. It complements the [nearest-partner search for a different span-65 shape](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md), whose CRT condition concerns translating between two prime windows rather than matching their internal offsets.

## Exact replay

```js

function scan(H,m){
const K=Math.floor(H/m),out=new Map(),sg=(a)=>{let s="";while(a.length>1){const t=[];for(let i=1;i<a.length;i++){const v=a[i]-a[i-1]; if(a.length<4)s+=v>0?"+":v<0?"-":"0";t.push(Math.abs(v));}a=t;}return s;};
const valid=A=>[3,5,7].every(p=>new Set(A.map(x=>x%p)).size<p);
for(let e=1;e<=K;e++)for(let f=-K;f<=K;f++)if(f)for(let g=-K;g<=K;g++)if(g){const d=-e-f-g;if(!d||Math.abs(d)>K)continue;
const T=-m*(e*e+f*f+g*g+d*d)/2,E=e**3+f**3+g**3+d**3,A=3*d*g*(d+g);
for(let a=1;a<H-1;a++){if(a+m*f<=0||a+m*f>H)continue;const Z=T-f*a,B=-6*d*Z*g+3*m*(d*d*g*g-d**3*g),C=3*d*d*f*a*a+3*d*Z*Z+3*m*(d*d*f*f*a+d**3*Z)+m*m*d*d*E;
let bs;if(A===0){if(B===0){if(C!==0)continue;bs=Array.from({length:H-a-1},(_,i)=>i+a+1);}else bs=[-C/B];}else{const J=B*B-4*A*C; if(!Number.isSafeInteger(J))throw Error("discriminant size"); if(J<0)continue;const h=Math.round(Math.sqrt(J));if(h*h!==J)continue;bs=[(-B+h)/(2*A),(-B-h)/(2*A)];}
for(const b of bs){if(!Number.isInteger(b)||b<=a||b>=H||b+m*g<=0||b+m*g>H)continue;
const c=(Z-g*b)/d;if(!Number.isInteger(c)||c<=b||c>H||c+m*d<=0||c+m*d>H)continue;
const X=[0,a,b,c],Y=[m*e,a+m*f,b+m*g,c+m*d].sort((x,y)=>x-y);if(new Set(X.concat(Y)).size!==8||!valid(X))continue;
const s=sg(X);if(s.includes("0")||s!==sg(Y))continue;
if(X.reduce((s,x)=>s+x*x*x,0)!==Y.reduce((s,x)=>s+x*x*x,0))throw Error([X,Y]);
out.set([X,Y].join(";"),[Math.max(c,Y[3]),X,Y,s]);}
}}
return [...out.values()].sort((a,b)=>a[0]-b[0]);}

function prefix(A,B,bnd){
const min=Math.min(...A,...B),H=Math.max(...A,...B)-min;
const G=T=>T.slice(1).map((v,i)=>v-T[i]);
function rec(g){let v=[g[0]],s=0;while(g.length>1){let a=[];for(let i=1;i<g.length;i++){const x=g[i]-g[i-1];if(!x)return null;s=2*s+(x>0?1:0);a.push(Math.abs(x));}g=a;v.push(g[0]);}return [s,v];}
const C=G(A),D=G(B),lo1=A[0]-min,lo2=B[0]-min,hi1=H-(A[3]-min),hi2=H-(B[3]-min);
let best=bnd-H, result;
for(let b=1;b+2<best;b++)for(let c=1;b+c+1<best;c++){
const f=rec([b+lo1,...C,c+hi1]),g=rec([b+lo2,...D,c+hi2]); if(!f||!g||f[0]!==g[0])continue;
let I=[[1,best-b-c-1,1,0,0]];
for(let k=0;k<5&&I.length;k++){
 let J=[];for(const [l,u,a,q,r]of I){const x=f[1][k]-q,y=g[1][k]-r;
 for(const z of [-1,1]){const inc=-z*a;
 const t1=z*x,t2=z*y,mn=inc===1?Math.max(l,1-Math.min(t1,t2)):l,mx=inc===-1?Math.min(u,Math.min(t1,t2)-1):u;
 if(mn<=mx)J.push([mn,mx,inc,z*x,z*y]);}}
 I=J;}
if(I.length){const a=Math.min(...I.map(x=>x[0]));best=b+c+a;result=[a,b,c];}
}
return result?[H+best+1,result]:null;
}
const candidates=scan(1005,105);
if(candidates.map(z=>z[0]).join()!=="555,555,690,690,777,777,916,916")throw Error("inner census");
for(const [_,A,B] of candidates)if(prefix(A,B,1009))throw Error("prefix survives");
const X=[0,196,417,537,807,972,1164,1354], Y=[0,196,447,492,837,957,1164,1354];
function obs(x){let a=x.slice(1).map((v,i)=>v-x[i]),s="";while(a.length>1)a=a.slice(1).map((v,i)=>{const d=v-a[i];s+=Math.sign(d)+1;return Math.abs(d);});return [s,a[0]];}
const a=obs(X),b=obs(Y);
const residue=x=>x.map(v=>v%105).sort((a,b)=>a-b).join();
if(a[0]!==b[0]||a[0].includes("1")||a[1]!==3||b[1]!==33||residue(X)!==residue(Y))throw Error("witness");
for(let k=1;k<=3;k++)if(X.reduce((s,v)=>s+v**k,0)!==Y.reduce((s,v)=>s+v**k,0))throw Error("moments");
for(const p of [3,5,7,11])if(new Set(X.concat(Y).map(v=>v%p)).size>=p)throw Error("wheel");
```
