# A sibling-parity loss certificate for the binary-gated Gilbreath lane

Start with the [cumulative gate loss bound](https://github.com/eliottcassidy2000/math/blob/c6db6a5186b0271cb75f8ba3ce0b3a05170ebeed/research/littlewood-gilbreath-binary-lane-gate-cost-and-persistent-spike.md), the [short exceptional tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/5a21e9c07f498ae867d6898a2faeab21c833adac/abstract-concepts/gilbreath-pascal-gate-low-loss-path-polynomial-count.md), and the [degree-ten trace clock certificate](https://github.com/eliottcassidy2000/math/blob/68271bec08dc7c960c5eaff91d3fc7ed2cbcac94/research/cauchy-gilbreath-primitive-trace-path-cooling-certificate.md). A second binary tape can improve the certifiable cooling time. It records the parity of the integer lane, not a second gate.

## Local loss and backward path

The update with gate g in {0,1} and two nonnegative heights x,y is z=||x−g|−|y−g||. Its parity is (x+y) mod 2 regardless of g. If z≥2, let L be the larger parent and S the smaller, with p=S mod 2. The loss L−z is at least
```
w(g,p) = p + 2g(1−p).
```
At g=0 the loss equals S. At g=1 with S≥1 the loss is still S. At g=1 and S=0, a hot output requires L≥4 and the loss is 2. So the cost of a backward edge is a function of the **sibling's** parity, and is never smaller than g. The four local lower costs are sharp on hot outputs.

Propagate the given height parity by XOR. Walk backward from a hot output always choosing a larger parent. Every vertex on that path remains hot. If M bounds the initial height, charge a terminal source an extra 1 if its observed parity disagrees with M mod 2. If D is the minimum total cost of any path including this source charge, then a hot output of parity q must satisfy `2+q ≤ z ≤ M−D`. This is a sound upper-bound test even when a minimizing backward path cannot be realized by any integer lane.

## Degree-ten trace clock

Use N=1023, α a primitive root of X^10+X^3+1 over F₂, γ=1+α=α^77, and W(i)=Tr(α^i). Take the gate at parent position j and time t−1 to be W(i) at i=j+77(t−1) mod N. Allow the initial integer-lane parity to be either identically zero or the shifted clock W(j+s), with all starting heights at most 10. Its parity at time t is W(j+77t+s), since the integer update preserves the XOR recurrence. The two parents have phase indices i−77 and i−76; their parity bits at time t−1 are respectively W(i+s) and W(i+s+1). Thus the edge costs use the opposite bit, and the initial source charge is W(i+77+s), or zero for the even lane.

The unmarked path test needs 47 double steps. With the parity mark, the least guaranteed times **for this path bound** among the 1023 relative shifts range from **22** (shift 793 only) to **43** (shift 0 only); the all-even lane needs **28**. In the latter case each active gate costs 2, so the old fifth-visit certificate at step 28 already suffices. These are uniform bounds over integer heights in the specified synthetic parity classes, not claims of sharp nonlinear cooling times. A moving prime window has not been shown to supply such a trace gate or parity lane.

## Replay

```js
const N=1023,Q=1024,poly=1033,e=[],log=new Int16Array(Q).fill(-1);for(let x=1;log[x]<0;x=(x<<1)^((x&512)?poly:0)){log[x]=e.length;e.push(x)}
if(e.length!==N)throw Error('not primitive');
const lg=log[3], a=(N-lg)%N,b=(a+1)%N, W=new Uint8Array(2*N+5);
for(let i=0;i<N;i++){let v=0,h=i;for(let j=0;j<10;j++,h=2*h%N)v^=e[h];if(v>1)throw Error('not trace');W[i]=W[i+N]=v;} W[2*N]=W[0];W[2*N+1]=W[1];
const i0=Array.from({length:N},(_,i)=>(i+a)%N),i1=Array.from({length:N},(_,i)=>(i+b)%N);
const M=10,d=new Int16Array(N),f=new Int16Array(N);
function hit(s){let old=d,cur=f;const pw=i=>s<0?0:W[i+s];
for(let i=0;i<N;i++)old[i]=pw((i+lg)%N);
for(let t=1;t<=90;t++){let ok=true;for(let i=0;i<N;i++){let g=W[i],L=pw(i),R=pw(i+1),v=Math.min(old[i0[i]]+R+2*g*(1-R),old[i1[i]]+L+2*g*(1-L));cur[i]=v;
if(M-v>=2+pw((i+lg)%N))ok=false;
}if(ok)return t;[old,cur]=[cur,old];}return 91;
}
let hist={},lo=90,hi=0,best=[],worst=[];
for(let s=0;s<N;s++){let t=hit(s);hist[t]=(hist[t]??0)+1;if(t<lo){lo=t;best=[]}if(t>hi){hi=t;worst=[]}if(t===lo)best.push(s);if(t===hi)worst.push(s);}
const result={lg,even:hit(-1),coinit:hit(0),hist,lo,hi,best:best.slice(0,12),worst:worst.slice(0,12)};console.log(result); if(lo!==22||hi!==43||coerce(result.even)!==28||String(best)!=='793'||String(worst)!=='0')throw Error('certificate'); function coerce(x){return Number(x);} 
```
