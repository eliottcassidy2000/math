# Adaptive read costs for the four two-prime angular tests

[Weil's full limiting law](https://github.com/eliottcassidy2000/math/blob/6a4d1066d9da3e61a6f2940e42d1a034223a467e/research/weil-pollock-two-prime-quartet-count-pairwise-independence.md) shows pairwise independence without joint independence for four marked tests. The complete labeled law matters if a reader can decide what to inspect next. In this finite readout model the angles themselves are hidden, and each read reveals exactly one of the membership bits for U,V,U+V,U−V in the centered arc [−r,r] on the unit circle. This is not a claim about the arithmetic cost of representing a given norm. Under the uniform two-angle model put r=3 asin(1/√27)/π, and N equal to the number of passing bits. The sharp expected numbers of noiseless reads are:

| Target | Optimal cost | Approximation |
|---|---|---:|
| Determine exact N | 4−2r+2r² | 3.699 |
| N≥1 | 4−12r+13r² | 2.225 |
| N≥2 | 2+8r−20r² | 2.795 |
| N≥3 | 1+2r | 1.370 |

For the last starting point, read U. If it fails, stop; if it passes, read V. The mask with only U,V set has zero mass: inside the central square one of the two sum/difference tests always passes. Conversely if at least three pass and a basic bit is absent, both compound bits and the other basic must hold, which is impossible. Thus U and V determine the threshold N≥3. They do not determine N=4.

## Labeled moment ledger and exact optimality

For r in [0.18,0.19] each pair probability is 4r² by Haar uniformity, and each singleton probability is 2r. Of the four triple intersections, the two that include both basic bits U,V have area 3r² (the square of side 2r minus two triangles of leg r). The other two have area 2r²: at fixed basic coordinate u, the two compound arcs overlap in a single interval of length 2r−2|u|, with no wraparound since 4r<1. This also equals the four-way intersection (|u|+|v|<r). Subset Möbius inversion gives all 16 mask masses exactly, including the absent masks.

Use unnormalized expected residual cost to avoid dividing by the posterior probability. On a state with compatible masks S, return zero if its target is already determined. Otherwise each allowed next read pays total state mass first, then the optimal costs of its two child states. Minimize over the unread bits. The following small certificate compares all candidate quadratics over the entire rational interval [0.18,0.19] by checking endpoints and an interior minimum when needed. It proves optimality, not just the cost of particular strategies. For the third threshold the uniform formula is read only as N≥3; N=4 has a different bill.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
function I(m){const k=pc(m);return k===0?[1,0,0]:k===1?[0,2,0]:k===2?[0,0,4]:k===3?[0,0,(m&3)===3?3:2]:[0,0,2];}
const z=[0,0,0], add=(p,q)=>p.map((x,k)=>x+q[k]),sub=(p,q)=>p.map((x,k)=>x-q[k]);
const P=Array.from({length:16},(_,m)=>Array.from({length:16},(_,t)=>t).filter(t=>(m&t)===m).reduce((a,t)=>add(a,I(t).map(x=>x*(-1)**pc(t^m))),z));
const SIGN_DEN=10000n,L=1800n,U=1900n;
const ev=([a,b,c],v,d)=>BigInt(a)*d*d+BigInt(b)*v*d+BigInt(c)*v*v;
function nonneg(p){if(ev(p,L,SIGN_DEN)<0n||ev(p,U,SIGN_DEN)<0n)return false;const [a,b,c]=p.map(BigInt),v=-b,d=2n*c;if(c>0n&&v*SIGN_DEN>L*d&&v*SIGN_DEN<U*d&&ev(p,v,d)<0n)return false;return true;}
function solve(kind){
 const W=P.map((v,i)=>[v,i]).filter(([v])=>v.some(Boolean));
 function f(mask,bits){
  const S=W.filter(([,m])=>(m&mask)===bits);
  if(new Set(S.map(([,m])=>kind(pc(m)))).size<2)return z;
  const mass=S.reduce((v,[p])=>add(v,p),z),C=[];
  for(let t=1;t<16;t*=2)if(!(mask&t))C.push(add(mass,add(f(mask|t,bits),f(mask|t,bits|t))));
  const h=C.find(x=>C.every(y=>nonneg(sub(y,x))));if(!h)throw Error("changing optimal action");
  return h;
 }
 return f(0,0);
}
const ans=[solve(n=>n),...([1,2,3].map(v=>solve(n=>n>=v)))];
if(String(ans)!=="4,-2,2,4,-12,13,2,8,-20,1,2,0")throw Error("expected query bills");

```
