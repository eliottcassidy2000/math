# Widened center cover: the cut has the true slope and new exact optima

In the nonexceptional-prime [grouped CRT-center model](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md), require 888D distinct products with read distance at least 192D. Exclude the 72D forced centers from the cost. Then:

1. The true optimum on both rails is (650831/2002)D+O(1). Thus the [cut slope](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) is attained, including all zero-price quotas.
2. The integer cut is attained on both rails at every D=4^h, 1≤h≤12. In particular the newly constructed optima are 83,224/83,222 at D=256, 332,893/332,893 at D=1024, and 1,331,569/1,331,569 at D=4096. The D=1 optimum is known separately. No assertion of all-exponent integer equality or of the optimal correction period is made.

## Physical inventories and the mask-96 priority

Take every mandatory center and every extra center priced above four. The remaining optional price-four centers have nine possible positive-price stocks: a single 3, 5, 48, 72, 208 or 386; two 36s; a 36 with a 260; or two 768s. The mask numbers here name read words, not their prices. The price-two mask 9 occurs only in the already purchased part of this selection. The [zero-waste calculation](https://github.com/eliottcassidy2000/math/blob/99d337a80611e192a1531e45461ad16d41e14ecc/research/collatz-widened-forced-and-premium-centers-zero-price-waste.md) shows why its stock is the tight coordinate.

Start at the old length-888 mask vector times D. Shift δ units onto masks 5,8,257 and off 1,9,260. In the limiting stock choose δ/D=15/91, exactly saturating the available mask-9 count of 3079/91 per unit. In the finite replay choose δ=34D minus the purchased mask-9 count. Within the price-four layer meet the residual single-mask demands; then use as many mixed 36/260 centers as the residual 260 count, before paying for any 36 pairs. Round odd residual pair demands up in the integer construction. Within each positive-price stock, select centers richest in **mask 96** first, breaking a tie in favor of mask 530 for the integer census. This is the useful extra mark: a uniform selection by price shape alone can miss the mask-96 quota. This priority uses actual center inventories and does not spend a product twice.

At exact finite widths the Möbius count for each reduced-denominator type is computed on the half-open pieces of the physical interval arrangement. Every selected center type is within its integer stock; the resulting per-mask capacity dominates the requested vector and each of the 1,023 distances is checked. The integral banks lift by the same fixed-center construction as the source. At width 256, the minus bank uses every premium center and wastes no positive price. The plus bank uses the allowed two-unit slack.

## Passing the limiting certificate to actual widths

For each half-open piece [L,R) and reduced denominator d, the leading stock density is φ(d)(R−L), using the endpoint slopes. The difference between actual stock and its slope times D is O(1) for each of the fixed finitely many types: apply the [denominator floor sum](https://github.com/eliottcassidy2000/math/blob/a4005e8330a3dee0d5b66ffa8643cfe12e1d2cbc/research/collatz-widened-center-price-exact-period-thirty.md) to the affine endpoints. Both rails have the same densities by the [interior reflection](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md). The exact rational replay checks a limiting selection with cost 650831/2002 and enough capacity for every mask, including the unpriced ones. Neither this selection nor the integral replay uses a continuous solver.

For an integer upper bound, use δ=floor(15D/91) in the target vector. Its distance follows by convex interpolation: the replay checks both the unshifted vector and the rational endpoint. Round each limiting selected count down and clip it to the actual stock. The resulting center loss and every mask deficit are bounded uniformly in D. Buy O(1) further centers to repair the deficits: every non-584 mask has total stock density strictly greater than its requirement, as checked in the replay, so an unsatisfied mask can be filled by unused stock. This adds at most one center per missing product. Mask 584 itself is always supplied exactly by the mandatory centers. The matching lower slope follows from the cut. This identifies the slope of the [eventual integer recurrence](https://github.com/eliottcassidy2000/math/blob/ebafc4d6d08b0d25d887a067c00698a7ab7e7e49/research/ramanujan_collatz_true_widened_center_optimum_eventual_period.md), not its minimal period. It does not price calibration under a different fault model, or prove Collatz descent.

## Exact replay (Node.js)

```js

const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,y)=>(x%y+y)%y, ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const divs=n=>{let v=[];for(let d=1;d*d<=n;d++)if(n%d===0){v.push(d);if(d*d!==n)v.push(n/d);}return v};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s;};
const P=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n))throw Error("phase");
 if(n===7502)throw Error("cap boundary");if(n>7502)continue;
 P.set(n,[...(P.get(n)??[]),i]);
}
const H=new Map(), W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
for(const [n,L] of P)for(const d of divs(n)) H.set(d,[...(H.get(d)??[]),[n,L]]);
const Q=Z.reduce((u,[a])=>lcm(u,242n*BigInt(a)),1n);
const cmp=([a,b],[c,d])=>a<c?-1:a>c?1:b<d?-1:b>d?1:0;

const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const F=new Map(), base=Array(A.length).fill(0n);
const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),x=h*BigInt(d-b);return [x,x+12n*BigInt(b)*h]});
const E=[...new Set(ep)].sort((a,b)=>a<b?-1:1);
for(let i=0;i+1<E.length;i++){
 const L=E[i],R=E[i+1], I=Z.reduce((s,_,j)=>s|((ep[2*j]<=L&&L<ep[2*j+1])?1<<j:0),0);
 for(const [d,rows] of H){
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(I&(1<<j)),0);if(!a)continue;if(!A.includes(a))throw Error("new mask "+a);v[A.indexOf(a)]++;seed||=n===4752&&a===584;}
  if(v.every(x=>!x))continue;
  const phi=divs(d).reduce((s,e)=>s+mu(d/e)*e,0),c=(R-L)*BigInt(phi);
  if(seed){v.forEach((x,j)=>base[j]+=BigInt(x)*c);continue;}
  const k=v.join();F.set(k,(F.get(k)??0n)+c);
 }
}
const cost=v=>v.reduce((s,x,j)=>s+x*(W.get(A[j])??0),0), opts=[];
const pos=base.slice();
for(const [k,n] of F){const v=k.split(',').map(Number),w=cost(v);
 if(w>4)v.forEach((x,j)=>pos[j]+=BigInt(x)*n);
 if(w===4)opts.push([v,n]);
}
const U=182n*Q;
const x91=X.map((x,j)=>91*x+15*([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
const dot=(a,b)=>{let x=a&b,t=0;for(;x;x&=x-1)t^=1;return t};
for(const [xs,d] of [[X,192],[x91,192*91]])if(xs.reduce((a,b)=>a+b)!==d*37/8||Array.from({length:1023},(_,i)=>xs.reduce((s,x,j)=>s+x*dot(A[j],i+1),0)).some(z=>z<d))throw Error("read code");
const tgt=x91.map(x=>BigInt(x)*U/91n),cap=pos.map(n=>182n*n);
const need=a=>{const j=A.indexOf(a);return tgt[j]-cap[j]};
const rem=new Map();
for(const a of [48,72,3,5,386,208])rem.set(a+',1',need(a));
rem.set("36,1:260,1",need(260));rem.set("36,2",(need(36)-need(260))/2n);rem.set("768,2",need(768)/2n);
if(need(9)!==0n||[...rem.values()].some(x=>x<0n))throw Error("priced demand");
const priced=v=>v.flatMap((x,j)=>W.has(A[j])&&x?[[A[j],x]]:[]).join(':');
let chosen=0n;
for(const [k,n] of F)if(cost(k.split(',').map(Number))>4)chosen+=182n*n;
for(const [v,n] of [...opts].sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)])){
 const k=priced(v),r=rem.get(k);if(r===undefined)throw Error("new shape");
 const take=r<182n*n?r:182n*n;rem.set(k,r-take);chosen+=take;
 v.forEach((x,j)=>cap[j]+=BigInt(x)*take);
}
if([...rem.values()].some(Boolean)||cap.some((n,j)=>n<tgt[j]))throw Error("infeasible");
if(chosen*2002n!==650831n*U)throw Error("not tight "+Number(chosen)/Number(U));
const total=base.slice();for(const [k,n] of F)k.split(',').map(Number).forEach((x,j)=>total[j]+=BigInt(x)*n);
if(total.some((n,j)=>A[j]!==584&&182n*n<=tgt[j]))throw Error("no reserve");

function finite(D,neg){
const s=neg?-1n:1n,M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),x=h*(D*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b))+s*BigInt(b));return [x,x+D*12n*BigInt(b)*h]});
const E=[...new Set(ep)].sort((a,b)=>a<b?-1:1),F=new Map(),base=A.map(()=>0n);
for(let i=0;i+1<E.length;i++){
 const L=E[i],R=E[i+1], I=Z.reduce((s,_,j)=>s|((ep[2*j]<=L&&L<ep[2*j+1])?1<<j:0),0);
 for(const [d,rows] of H){
  const c=divs(d).reduce((s,e)=>s+BigInt(mu(d/e))*(ceil(R*BigInt(e),Q)-ceil(L*BigInt(e),Q)),0n);if(!c)continue;
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(I&(1<<j)),0);if(!a)continue;if(!A.includes(a))throw Error("new mask "+a);v[A.indexOf(a)]++;seed||=n===4752&&a===584;}
  if(v.every(x=>!x))continue;
  if(seed){v.forEach((x,j)=>base[j]+=BigInt(x)*c);continue;}
  const k=v.join();F.set(k,(F.get(k)??0n)+c);
 }
}
const cap=base.slice(),opts=[];
let S=cost(base.map(Number)),B=0,chosen=0n;
for(const [k,n] of F){const v=k.split(',').map(Number),w=cost(v);
 if(w>4){v.forEach((x,j)=>cap[j]+=BigInt(x)*n);chosen+=n;B+=(w-4)*Number(n);}
 if(w===4)opts.push([v,n]);
}
const delta=34n*D-cap[A.indexOf(9)];
const tgt=X.map((x,j)=>BigInt(x)*D+delta*BigInt([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
if(tgt.reduce((a,b)=>a+b)!==888n*D||tgt.some(x=>x<0n))throw Error('length');
for(let i=1;i<1024;i++)if(tgt.reduce((s,x,j)=>s+BigInt(dot(A[j],i))*x,0n)<192n*D)throw Error('distance');
if(base[A.indexOf(584)]!==72n*D)throw Error('anchors');
const demand=a=>tgt[A.indexOf(a)]-cap[A.indexOf(a)];
const rem=new Map();
for(const a of [48,72,3,5,386,208])rem.set(a+',1',demand(a));
rem.set("36,1:260,1",demand(260));rem.set("36,2",ceil(demand(36)-demand(260),2n));rem.set("768,2",ceil(demand(768),2n));
for(const [v,n] of opts.sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)]||b[0][A.indexOf(530)]-a[0][A.indexOf(530)])){
 const k=priced(v),r=rem.get(k);if(r===undefined||r<0n)throw Error("need");
 const take=r<n?r:n;rem.set(k,r-take);chosen+=take;
 v.forEach((x,j)=>cap[j]+=BigInt(x)*take);
}
const deficit=A.map((a,j)=>[a,Number(tgt[j]-cap[j])]).filter(([a,x])=>x>0);
return {D:Number(D),neg,delta:Number(delta),chosen:Number(chosen),lower:Math.ceil((1872*Number(D)-S-B)/4),deficit,rem:[...rem.values()].map(Number)};
}
const known=[[1298,1296],[5198,5200],[20803,20803],[83224,83222],[332893,332893],[1331569,1331569],[5326279,5326279],[21305121,21305121],[85220497,85220497],[340882002,340882000],[1363528003,1363528003],[5454112020,5454112022]];
for(let h=1;h<=12;h++) for(const s of [false,true]){
 const v=finite(4n**BigInt(h),s);
 if(v.chosen!==v.lower||v.chosen!==known[h-1][Number(s)]||v.deficit.length||v.rem.some(Boolean))throw Error("integer certificate "+h);
}
console.log("Verified the exact common slope and 24 integer optima.");
```
